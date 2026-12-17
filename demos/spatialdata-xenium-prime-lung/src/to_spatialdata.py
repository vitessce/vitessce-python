# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scanpy",
#   "igraph",
#   "h5py",
#   "tifffile>=2025.5.10",
#   "imagecodecs",
#   "zarr",
#   "dask",
#   "geopandas",
#   "shapely>=2",
#   "pyarrow",
#   "numpy",
#   "pandas",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Assemble a SpatialData store from the per-section Xenium files of BioImage Archive S-BIAD3797.

The deposit holds, per section, only some Xenium Onboard Analysis outputs, prefixed by the section name
(<section>_cells.parquet, _cell_boundaries.parquet, _transcripts.parquet, _cell_feature_matrix.h5,
_morphology.ome.tif), without experiment.xenium or morphology_focus/, so spatialdata-io's xenium reader
cannot read it. This script builds the elements directly (coordinate system "global", in micrometers):
- images/morphology_mip: maximum intensity projection of the DAPI z-stack (morphology.ome.tif),
  scaled from pixels to micrometers.
- shapes/cell_boundaries: cell outline polygons.
- points/transcripts: transcripts with quality value >= 20, morton-sorted for tiled access.
- tables/table: cell-by-gene AnnData (gene expression features only) annotating shapes/cell_boundaries:
  X = log-normalized (CSC), layers/counts = counts, the cells.parquet columns, Leiden clusters, and a UMAP.
"""
import argparse
import tempfile
from os.path import join

import dask
import dask.array as da
import dask.dataframe as dd
import geopandas as gpd
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import tifffile
import zarr
from shapely.geometry import Polygon
from spatialdata import SpatialData, read_zarr
from spatialdata.models import Image2DModel, PointsModel, ShapesModel, TableModel
from spatialdata.transformations import Identity, Scale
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

CS = "global"
SHAPES_KEY = "cell_boundaries"
MIN_QV = 20
DEFAULT_PIXEL_SIZE = 0.2125  # Xenium morphology image pixel size, in micrometers.
CHUNK_SIZE = 1024


def decode(values):
    return pd.Series(values).map(lambda v: v.decode() if isinstance(v, bytes) else str(v)).to_numpy()


def read_table(prefix):
    adata = sc.read_10x_h5(f"{prefix}_cell_feature_matrix.h5", gex_only=True)
    adata.var_names_make_unique()
    adata.obs_names = pd.Index(decode(adata.obs_names))
    cells = pd.read_parquet(f"{prefix}_cells.parquet")
    cells.index = pd.Index(decode(cells["cell_id"]))
    cells = cells.drop(columns=["cell_id"]).reindex(adata.obs_names)
    for col in cells.columns:
        adata.obs[col] = cells[col].to_numpy()
        if adata.obs[col].dtype == object:
            adata.obs[col] = adata.obs[col].astype(str).astype("category")
    adata.obs["cell_id"] = adata.obs_names.to_numpy()
    adata.obs["region"] = pd.Categorical([SHAPES_KEY] * adata.n_obs)
    adata.obsm["spatial"] = cells[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float32)

    # Leiden clusters and a UMAP for the cell sets and embedding views.
    adata.X = sp.csr_matrix(adata.X, dtype=np.float32)
    adata.layers["counts"] = adata.X.copy()
    sc.pp.filter_cells(adata, min_counts=10)
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30)
    sc.pp.neighbors(adata)
    sc.tl.umap(adata, random_state=0)
    sc.tl.leiden(adata, resolution=1.0, flavor="igraph", n_iterations=2, random_state=0)
    adata.obs["leiden"] = pd.Categorical(
        [f"Cluster {c}" for c in adata.obs["leiden"]],
        categories=[f"Cluster {c}" for c in sorted(adata.obs["leiden"].unique(), key=int)],
    )
    adata.obsm["X_umap"] = adata.obsm["X_umap"].astype(np.float32)
    adata.obsm.pop("X_pca", None)
    adata.varm.clear()
    adata.obsp.clear()
    for key in ["log1p", "pca", "neighbors", "umap", "leiden"]:
        adata.uns.pop(key, None)
    adata.var = adata.var[[c for c in ["gene_ids", "feature_types"] if c in adata.var.columns]].copy()
    adata.X = sp.csc_matrix(adata.X, dtype=np.float32)
    return adata


def read_boundaries(prefix, cell_ids):
    df = pd.read_parquet(f"{prefix}_cell_boundaries.parquet")
    df["cell_id"] = decode(df["cell_id"])
    df = df[df["cell_id"].isin(cell_ids)]
    keys, geometries = [], []
    for cell_id, group in df.groupby("cell_id", sort=False):
        coords = group[["vertex_x", "vertex_y"]].to_numpy()
        if len(coords) < 3:
            continue
        polygon = Polygon(coords)
        if not polygon.is_valid:
            polygon = polygon.buffer(0)
        if polygon.geom_type == "MultiPolygon":
            polygon = max(polygon.geoms, key=lambda g: g.area)
        if polygon.is_empty:
            continue
        keys.append(cell_id)
        geometries.append(polygon)
    return gpd.GeoDataFrame(geometry=geometries, index=pd.Index(keys))


def read_transcripts(prefix):
    columns = ["x_location", "y_location", "z_location", "feature_name", "cell_id", "qv", "overlaps_nucleus"]
    df = pd.read_parquet(f"{prefix}_transcripts.parquet", columns=columns)
    df = df[df["qv"] >= MIN_QV]
    return pd.DataFrame({
        "x": df["x_location"].to_numpy(dtype=np.float32),
        "y": df["y_location"].to_numpy(dtype=np.float32),
        # Named z_location (rather than z) so that the points are treated as 2D.
        "z_location": df["z_location"].to_numpy(dtype=np.float32),
        "cell_id": decode(df["cell_id"]),
        "overlaps_nucleus": df["overlaps_nucleus"].astype(np.uint8).to_numpy(),
        "qv": df["qv"].to_numpy(dtype=np.float32),
        "feature_name": decode(df["feature_name"]),
    })


def read_morphology_mip(path):
    """Lazily compute the maximum intensity projection of the (Z, Y, X) morphology OME-TIFF."""
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        axes, shape = series.axes, series.shape
        pixel_size = DEFAULT_PIXEL_SIZE
        if tif.ome_metadata:
            image = tifffile.xml2dict(tif.ome_metadata)["OME"]["Image"]
            image = image[0] if isinstance(image, list) else image
            pixel_size = float(image["Pixels"].get("PhysicalSizeX", DEFAULT_PIXEL_SIZE))
    z = zarr.open(tifffile.imread(path, aszarr=True, series=0, level=0), mode="r")
    arr = da.from_zarr(z)
    keep = [i for i, (ax, n) in enumerate(zip(axes, shape)) if ax in "YX" or n > 1]
    arr = arr.reshape(tuple(shape[i] for i in keep))
    kept_axes = "".join(axes[i] for i in keep)
    if arr.ndim == 3:
        arr = arr.max(axis=kept_axes.index("Z") if "Z" in kept_axes else 0)
    print(f"Morphology image {shape} ({axes}) -> MIP {arr.shape}; pixel size {pixel_size} um")
    return arr[np.newaxis, ...].rechunk((1, CHUNK_SIZE, CHUNK_SIZE)), pixel_size


def process(input_dir, section, output_path):
    prefix = join(input_dir, section)
    table = read_table(prefix)
    shapes = read_boundaries(prefix, set(table.obs_names))
    table = table[table.obs_names.isin(shapes.index)].copy()
    shapes = shapes.loc[table.obs_names]
    print(f"{table.n_obs:,} cells x {table.n_vars:,} genes; {table.obs['leiden'].nunique()} Leiden clusters")

    image, pixel_size = read_morphology_mip(f"{prefix}_morphology.ome.tif")
    identity = {CS: Identity()}
    sdata = SpatialData(
        images={
            "morphology_mip": Image2DModel.parse(
                image, dims=("c", "y", "x"), c_coords=["DAPI"],
                scale_factors=[2, 2, 2, 2, 2], chunks=(1, CHUNK_SIZE, CHUNK_SIZE),
                transformations={CS: Scale([pixel_size, pixel_size], axes=("y", "x"))},
            ),
        },
        shapes={SHAPES_KEY: ShapesModel.parse(shapes, transformations=identity)},
        tables={"table": TableModel.parse(table, region=SHAPES_KEY, region_key="region", instance_key="cell_id")},
    )
    sdata.write(output_path, overwrite=True)

    # Make the transcripts ready for tiled access in Vitessce.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - ../spatialdata-xenium-rep1/src/morton_sort_points.py
    sdata = read_zarr(output_path)
    tx = read_transcripts(prefix)
    print(f"{len(tx):,} transcripts with qv >= {MIN_QV}")
    sdata["transcripts"] = PointsModel.parse(
        dd.from_pandas(tx, npartitions=max(1, len(tx) // 2_000_000)),
        feature_key="feature_name", instance_key="cell_id", transformations=identity,
    )
    sdata = sdata_morton_sort_points(sdata, "transcripts")
    ddf = sdata_points_process_columns(sdata, "transcripts", var_name_col="feature_name", table_name="table")
    if "transform" in ddf.attrs:
        del ddf.attrs["transform"]
    sdata["transcripts_with_morton_codes"] = PointsModel.parse(
        ddf, feature_key="feature_name", instance_key="cell_id", transformations=identity,
    )
    sdata.write_element("transcripts_with_morton_codes")
    sdata_points_modify_row_group_size(sdata, "transcripts_with_morton_codes", row_group_size=25_000)
    print(read_zarr(output_path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input_dir", type=str, required=True, help="Directory with the <section>_* files")
    parser.add_argument("-s", "--section", type=str, required=True, help="Section name, e.g., GSK_A61LNG3FFPE1S14_X")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input_dir, args.section, args.output)
