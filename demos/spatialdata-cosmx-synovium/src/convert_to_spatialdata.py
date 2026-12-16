# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scanpy",
#   "igraph",
#   "numpy",
#   "pandas",
#   "scipy",
#   "dask",
#   "geopandas",
#   "shapely>=2",
#   "pyarrow",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert one CosMx SMI legacy flat-file export (without images) to a SpatialData store.

Inputs, prefixed by the run name (e.g., Run5654_399G0_32G77):
<run>_exprMat_file.csv, <run>_metadata_file.csv, <run>_fov_positions_file.csv, <run>_tx_file.csv,
<run>-polygons.csv (cell outlines), and the study's SampleFOV-condition.csv (patient and condition per FOV).

Elements written (coordinate system "global", in CosMx pixels; see below):
- shapes/cell_boundaries: cell outline polygons from the polygons file.
- points/transcripts: all transcripts, morton-sorted for tiled access in Vitessce.
- tables/table: cell-by-gene AnnData annotating shapes/cell_boundaries
  (X = log-normalized, layers/counts = raw counts), with the cell metadata,
  the patient and condition of each FOV, Leiden clusters, and a UMAP.

CosMx global coordinates count y upwards, whereas Vitessce (like images) counts y downwards.
To show the tissue as acquired, we use X = x_global_px - x_min and Y = y_max - y_global_px.
The export records no pixel size, so the coordinates stay in pixels.
"""
import argparse
import tempfile
from os.path import join

import dask
import dask.dataframe as dd
import geopandas as gpd
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from anndata import AnnData
from shapely.geometry import Polygon
from spatialdata import SpatialData, read_zarr
from spatialdata.models import PointsModel, ShapesModel, TableModel
from spatialdata.transformations import Identity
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
NON_GENE_PREFIXES = ("NegPrb", "SystemControl", "FalseCode", "Negative", "Custom")


def cell_keys(fov, cell_id):
    return pd.Series(fov).astype(int).astype(str).to_numpy() + "_" + pd.Series(cell_id).astype(int).astype(str).to_numpy()


def load_polygons(path, x_min, y_max):
    df = pd.read_csv(path, engine="pyarrow")
    df["key"] = cell_keys(df["fov"], df["cellID"])
    df["X"] = df["x_global_px"] - x_min
    df["Y"] = y_max - df["y_global_px"]
    keys, geometries = [], []
    for key, group in df.groupby("key", sort=False):
        coords = group[["X", "Y"]].to_numpy()
        if len(coords) < 3:
            continue
        polygon = Polygon(coords)
        if not polygon.is_valid:
            polygon = polygon.buffer(0)
        if polygon.is_empty:
            continue
        if polygon.geom_type == "MultiPolygon":
            polygon = max(polygon.geoms, key=lambda g: g.area)
        keys.append(key)
        geometries.append(polygon)
    return gpd.GeoDataFrame(geometry=geometries, index=pd.Index(keys))


def build_table(input_dir, run, conditions, x_min, y_max, tx_targets):
    expr = pd.read_csv(join(input_dir, f"{run}_exprMat_file.csv"), engine="pyarrow")
    expr = expr[expr["cell_ID"] != 0]  # cell_ID 0 sums the transcripts outside of cells.
    meta = pd.read_csv(join(input_dir, f"{run}_metadata_file.csv"))
    meta.index = cell_keys(meta["fov"], meta["cell_ID"])
    obs_index = cell_keys(expr["fov"], expr["cell_ID"])
    meta = meta.loc[obs_index]

    gene_cols = [c for c in expr.columns if c not in ("fov", "cell_ID") and not c.startswith(NON_GENE_PREFIXES)]

    # Column names may have been mangled by R (e.g., "HLA.A"); use the transcript file's names (e.g., "HLA-A").
    def fix_name(col):
        alt = col.replace(".", "-")
        return alt if (col not in tx_targets and alt in tx_targets) else col

    obs = meta.drop(columns=["fov", "cell_ID"]).copy()
    obs.insert(0, "fov", pd.Categorical(meta["fov"].astype(int).astype(str)))
    obs.insert(1, "fov_cell_ID", meta["cell_ID"].astype(int).to_numpy())
    fov_names = [f"{run}_F{int(f):03d}" for f in meta["fov"]]
    obs["patient"] = pd.Categorical(conditions["PatientID"].reindex(fov_names).fillna("unknown").astype(str).to_numpy())
    obs["condition"] = pd.Categorical(conditions["Condition"].reindex(fov_names).fillna("unknown").astype(str).to_numpy())
    obs["region"] = pd.Categorical([SHAPES_KEY] * len(obs))
    obs["cell_id"] = np.asarray(obs_index)

    adata = AnnData(
        X=sp.csr_matrix(expr[gene_cols].to_numpy(dtype=np.float32)),
        obs=obs,
        var=pd.DataFrame(index=pd.Index([fix_name(c) for c in gene_cols])),
    )
    adata.obs_names = pd.Index(obs_index)
    adata.obsm["spatial"] = np.stack([
        meta["CenterX_global_px"].to_numpy() - x_min,
        y_max - meta["CenterY_global_px"].to_numpy(),
    ], axis=1).astype(np.float32)

    # Leiden clusters and a UMAP for the cell sets and embedding views.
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
    adata.X = sp.csc_matrix(adata.X, dtype=np.float32)
    return adata


def load_transcripts(input_dir, run, x_min, y_max):
    tx = pd.read_csv(
        join(input_dir, f"{run}_tx_file.csv"),
        usecols=["fov", "cell_ID", "x_global_px", "y_global_px", "z", "target", "CellComp"],
        engine="pyarrow",
    )
    return pd.DataFrame({
        "x": (tx["x_global_px"].to_numpy() - x_min).astype(np.float32),
        "y": (y_max - tx["y_global_px"].to_numpy()).astype(np.float32),
        # Named z_slice (rather than z) so that the points are treated as 2D.
        "z_slice": tx["z"].astype(np.int16).to_numpy(),
        "fov": tx["fov"].astype(np.int16).to_numpy(),
        "cell_id": np.where(tx["cell_ID"].to_numpy() == 0, "", cell_keys(tx["fov"], tx["cell_ID"])),
        "target": tx["target"].astype(str).to_numpy(),
        "CellComp": tx["CellComp"].astype(str).to_numpy(),
    })


def process(input_dir, run, conditions_path, output_path):
    # The frame: the extent of all FOVs (CosMx FOVs are at most 5472 x 4256 px).
    meta = pd.read_csv(join(input_dir, f"{run}_metadata_file.csv"), usecols=["CenterX_global_px", "CenterY_global_px"])
    pos = pd.read_csv(join(input_dir, f"{run}_fov_positions_file.csv"))
    x_min = min(pos["x_global_px"].min(), meta["CenterX_global_px"].min()) - 100
    y_max = max(pos["y_global_px"].max(), meta["CenterY_global_px"].max()) + 4400

    conditions = pd.read_csv(conditions_path, encoding="utf-8-sig").set_index("SampleFOV")

    tx = load_transcripts(input_dir, run, x_min, y_max)
    print(f"{len(tx):,} transcripts")

    adata = build_table(input_dir, run, conditions, x_min, y_max, set(tx["target"].unique()))
    shapes = load_polygons(join(input_dir, f"{run}-polygons.csv"), x_min, y_max)
    # Keep the cells that have both an outline and a table row.
    common = adata.obs_names.intersection(shapes.index)
    adata = adata[common].copy()
    shapes = shapes.loc[common]
    print(f"{adata.n_obs:,} cells x {adata.n_vars} genes; {adata.obs['leiden'].nunique()} Leiden clusters")

    identity = {CS: Identity()}
    sdata = SpatialData(
        shapes={SHAPES_KEY: ShapesModel.parse(shapes, transformations=identity)},
        tables={"table": TableModel.parse(adata, region=SHAPES_KEY, region_key="region", instance_key="cell_id")},
    )
    sdata.points["transcripts"] = PointsModel.parse(
        dd.from_pandas(tx, npartitions=max(1, len(tx) // 2_000_000)),
        feature_key="target", instance_key="cell_id", transformations=identity,
    )

    # Make the points ready for tiled access.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - ../spatialdata-cosmx-nsclc/src/convert_to_spatialdata.py
    sdata = sdata_morton_sort_points(sdata, "transcripts")
    ddf = sdata_points_process_columns(sdata, "transcripts", var_name_col="target", table_name="table")
    if "transform" in ddf.attrs:
        del ddf.attrs["transform"]
    sdata.points["transcripts"] = PointsModel.parse(ddf, feature_key="target", instance_key="cell_id", transformations=identity)

    sdata.write(output_path, overwrite=True)
    sdata = read_zarr(output_path)
    sdata_points_modify_row_group_size(sdata, "transcripts", row_group_size=25_000)
    print(sdata)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input_dir", type=str, required=True, help="Directory with the flat files")
    parser.add_argument("-r", "--run", type=str, required=True, help="Run name (file prefix), e.g., Run5654_399G0_32G77")
    parser.add_argument("-c", "--conditions", type=str, required=True, help="SampleFOV-condition.csv")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input_dir, args.run, args.conditions, args.output)
