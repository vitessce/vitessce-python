# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "spatialdata-io==0.7.2",
#   "anndata>=0.12,<0.13",  # anndata 0.13 (X as a None-keyed layer) breaks spatialdata 0.7.3 table validation
#   "geopandas",
#   "scanpy",
#   "igraph",
#   "rioxarray",  # lazy, windowed reads of the (uncompressed) mosaic TIFFs
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert one MERSCOPE region with a Baysor re-segmentation to a SpatialData store.

The BioImage Archive deposit (S-BIAD2376) holds, per region, the MERSCOPE outputs
(detected_transcripts.csv, images/) plus the study's Baysor segmentation
(baysor_cell_by_gene.csv, baysor_cell_metadata.csv, baysor_micron_space.parquet).
spatialdata-io's merscope reader expects the standard MERSCOPE file names, so the
Baysor files are linked under those names (cell_by_gene.csv, cell_metadata.csv)
in a temporary directory. The Baysor cell boundaries (in micrometers) are added
separately, at the same z-plane as the mosaic images.
"""
import argparse
import os
import shutil
import tempfile
from os.path import abspath, isdir, join

import dask
import geopandas as gpd
import pandas as pd
import scanpy as sc
from shapely import wkb
from shapely.geometry import MultiPolygon
from spatialdata import read_zarr
from spatialdata.models import PointsModel, ShapesModel
from spatialdata.transformations import get_transformation
from spatialdata_io import merscope
from vitessce.data_utils import (
    sdata_morton_sort_points,
    sdata_points_process_columns,
    sdata_points_modify_row_group_size,
)

# Keep dask's spill/shuffle files (e.g., from the `sort_values` in `sdata_morton_sort_points`)
# in the job's temp directory (TMPDIR, set by Snakemake's `tmpdir` resource).
# This overrides any `temporary-directory` in a user-level dask config (e.g., ~/.config/dask/*.yaml),
# which may point to a directory that does not exist on the machine running the job.
dask.config.set({"temporary-directory": tempfile.gettempdir()})

SLIDE_NAME = "skin"
# Standard MERSCOPE file name -> file name in the deposit.
FILE_NAMES = {
    "cell_by_gene.csv": "baysor_cell_by_gene.csv",
    "cell_metadata.csv": "baysor_cell_metadata.csv",
    "detected_transcripts.csv": "detected_transcripts.csv",
    "images": "images",
}


def add_clusters(table):
    # The deposit has no per-cell annotations, so we compute Leiden clusters
    # (and a UMAP) for the cell sets view. X remains the raw counts.
    adata = table.copy()
    sc.pp.filter_cells(adata, min_counts=10)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30)
    sc.pp.neighbors(adata)
    sc.tl.leiden(adata, resolution=1.0, flavor="igraph", n_iterations=2, random_state=0)
    sc.tl.umap(adata, random_state=0)
    leiden = adata.obs["leiden"].astype(str).map(lambda c: f"Cluster {c}")
    categories = [f"Cluster {c}" for c in sorted(adata.obs["leiden"].unique(), key=int)] + ["filtered"]
    table.obs["leiden"] = pd.Categorical(leiden.reindex(table.obs_names).fillna("filtered"), categories=categories)
    table.obsm["X_umap"] = (
        pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names).reindex(table.obs_names).fillna(0).to_numpy(dtype="float32")
    )


def read_boundaries(path, z_index):
    df = pd.read_parquet(path)
    df = df[df["ZIndex"] == z_index]
    geometry = [wkb.loads(bytes(g)) for g in df["Geometry"]]
    gdf = gpd.GeoDataFrame({"EntityID": df["EntityID"].astype(str).to_numpy()}, geometry=geometry)
    gdf = gdf[gdf.geometry.is_valid & ~gdf.geometry.is_empty]
    gdf.geometry = gdf.geometry.map(lambda g: g if isinstance(g, MultiPolygon) else MultiPolygon([g]))
    gdf.index = pd.Index(gdf["EntityID"].to_numpy())
    return gdf[["geometry"]]


def process(input_dir, region_name, z_layer, output_path):
    with tempfile.TemporaryDirectory() as tmp_dir:
        region_dir = join(tmp_dir, SLIDE_NAME, region_name)
        os.makedirs(region_dir)
        for standard_name, deposit_name in FILE_NAMES.items():
            os.symlink(abspath(join(input_dir, deposit_name)), join(region_dir, standard_name))

        sdata = merscope(
            region_dir,
            z_layers=z_layer,
            region_name=region_name,
            slide_name=SLIDE_NAME,
            cells_boundaries=False,
            backend="rioxarray",
        )

        dataset_id = f"{SLIDE_NAME}_{region_name}"
        points_key = f"{dataset_id}_transcripts"
        # The table annotates this (not yet present) shapes element.
        shapes_key = f"{dataset_id}_polygons"

        # Baysor cell boundaries (in micrometers, like the transcripts), at the same z-plane as the images.
        transformations = get_transformation(sdata[points_key], get_all=True)
        boundaries = read_boundaries(join(input_dir, "baysor_micron_space.parquet"), z_layer)
        table = sdata["table"]
        table_cell_ids = table.obs["EntityID"].astype(str)
        boundaries = boundaries[boundaries.index.isin(set(table_cell_ids))]
        sdata[shapes_key] = ShapesModel.parse(boundaries, transformations=transformations)
        print(f"{len(boundaries):,} cell boundaries for {table.n_obs:,} cells")

        add_clusters(table)

        if isdir(output_path):
            shutil.rmtree(output_path)
        sdata.write(output_path)

    # Re-read from disk, then make the transcripts ready for tiled access in Vitessce.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - ../spatialdata-merscope-mouse-brain/src/to_spatialdata.py
    sdata = read_zarr(output_path)
    transformations = get_transformation(sdata[points_key], get_all=True)

    sdata = sdata_morton_sort_points(sdata, points_key)
    ddf = sdata_points_process_columns(sdata, points_key, var_name_col="gene", table_name="table")
    if "transform" in ddf.attrs:
        del ddf.attrs["transform"]
    # Drop the unnamed row index column from the original CSV file.
    ddf = ddf.drop(columns=[c for c in ddf.columns if c.startswith("Unnamed")])

    morton_key = "transcripts_with_morton_codes"
    sdata[morton_key] = PointsModel.parse(ddf, feature_key="gene", transformations=transformations)
    sdata.write_element(morton_key)
    sdata_points_modify_row_group_size(sdata, morton_key, row_group_size=25_000)

    # Remove the unsorted copy of the transcripts to save space.
    sdata = read_zarr(output_path)
    del sdata[points_key]
    sdata.delete_element_from_disk(points_key)

    print(read_zarr(output_path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input_dir", type=str, required=True, help="Region directory (baysor_*.csv, baysor_micron_space.parquet, detected_transcripts.csv, images/)")
    parser.add_argument("-r", "--region_name", type=str, required=True, help="Name of the region (e.g., region_0)")
    parser.add_argument("-z", "--z_layer", type=int, default=3, help="Which z-plane of the mosaic images and boundaries to keep")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input_dir, args.region_name, args.z_layer, args.output)
