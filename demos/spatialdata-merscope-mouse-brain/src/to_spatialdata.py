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
#   "rioxarray",  # lazy, windowed reads of the (uncompressed, ~12 GB per channel) mosaic TIFFs
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
import os
import shutil
import tempfile
from os.path import abspath, isdir, join

import dask
import geopandas as gpd
import pandas as pd
import scanpy as sc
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

SLIDE_NAME = "mouse_brain"


def add_clusters(table):
    # This data release does not include cell type annotations,
    # so we compute Leiden clusters (and a UMAP) for the cell sets view.
    # X remains the raw counts.
    adata = table.copy()
    sc.pp.filter_cells(adata, min_counts=10)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30)
    sc.pp.neighbors(adata)
    sc.tl.leiden(adata, resolution=1.0, flavor="igraph", n_iterations=2)
    sc.tl.umap(adata)
    table.obs["leiden"] = adata.obs["leiden"].reindex(table.obs_names).cat.add_categories(["filtered"]).fillna("filtered")
    umap = adata.obsm["X_umap"]
    table.obsm["X_umap"] = (
        pd.DataFrame(umap, index=adata.obs_names).reindex(table.obs_names).fillna(0).to_numpy(dtype="float32")
    )


def process(input_dir, boundaries_path, region_name, z_layer, output_path):
    # spatialdata-io's merscope reader expects the files in a single directory
    # (cell_by_gene.csv, cell_metadata.csv, detected_transcripts.csv, images/).
    # The cell boundaries are handled separately below, as this dataset predates the
    # cell_boundaries.parquet output format.
    with tempfile.TemporaryDirectory() as tmp_dir:
        region_dir = join(tmp_dir, SLIDE_NAME, region_name)
        os.makedirs(region_dir)
        for name in os.listdir(input_dir):
            os.symlink(abspath(join(input_dir, name)), join(region_dir, name))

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

        # Cell boundaries (in micrometers, like the transcripts), at the same z-plane as the image.
        transformations = get_transformation(sdata[points_key], get_all=True)
        boundaries = gpd.read_parquet(boundaries_path)
        boundaries = boundaries[boundaries.geometry.is_valid]
        boundaries.geometry = boundaries.geometry.map(lambda g: g if isinstance(g, MultiPolygon) else MultiPolygon([g]))
        boundaries.index = boundaries["EntityID"].astype(str)
        boundaries.index.name = None
        # Only keep the boundaries of cells in the table (and vice versa is not required).
        table_cell_ids = set(sdata["table"].obs["EntityID"].astype(str))
        boundaries = boundaries[boundaries.index.isin(table_cell_ids)]
        sdata[shapes_key] = ShapesModel.parse(boundaries[["geometry"]], transformations=transformations)

        add_clusters(sdata["table"])

        if isdir(output_path):
            shutil.rmtree(output_path)
        sdata.write(output_path)

    # Re-read from disk, then make the transcripts ready for tiled access in Vitessce.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - https://github.com/vitessce/vitessce-python/blob/main/docs/notebooks/spatial_data_xenium_morton.ipynb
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


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input_dir', type=str, required=True, help='Directory with cell_by_gene.csv, cell_metadata.csv, detected_transcripts.csv, and images/')
    parser.add_argument('-b', '--boundaries', type=str, required=True, help='cell_boundaries.parquet (GeoParquet)')
    parser.add_argument('-r', '--region_name', type=str, required=True, help='Name of the region (e.g., slice2_replicate1)')
    parser.add_argument('-z', '--z_layer', type=int, default=3, help='Which z-plane of the mosaic images to keep')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    process(args.input_dir, args.boundaries, args.region_name, args.z_layer, args.output)
