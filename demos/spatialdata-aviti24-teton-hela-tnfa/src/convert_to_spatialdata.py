# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "spatialdata==0.7.3",
#   # anndata 0.13 exposes X as a None-keyed layer, which spatialdata 0.7.3 table validation rejects.
#   "anndata==0.12.19",
#   "scanpy==1.12.6",
#   "leidenalg",
#   "igraph",
#   "pyarrow",
#   "geopandas",
# ]
# ///
"""Convert an Element Biosciences AVITI24 (Teton CytoProfiling) RawCellStats parquet file to SpatialData.

RawCellStats has one row per cell, with:
- Cell, Well, WellLabel, Tile, X, Y (cell centroid in pixels, within its tile), Area (pixels)
- per-target counts for each batch of targets, as "{target}.{batch}" (whole cell)
  and "{target}_Nuclear.{batch}" (nucleus), plus "Unassigned.{batch}"
- cell paint morphology features (AreaShape_*, Intensity_*, Texture_*, ... for the CP01 and CP02 stains)

There are no images or segmentations in this deposit, so cells are represented as circles
(at their centroids, with the area of the cell).
The tiles are laid out on a grid by their row (R) and column (C) on the flow cell,
with a gap between tiles. Positions across tiles are therefore a layout, not stage coordinates.

Output elements:
- shapes/cells: one circle per cell
- tables/counts: (cells x targets) whole-cell counts (CSC), with a "nuclear" layer, Leiden clusters and a UMAP
- tables/morphology: (cells x cell paint features)
"""
import argparse
import re
import shutil
from os.path import isdir

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scanpy as sc
from scipy import sparse
from shapely import points
from spatialdata import SpatialData
from spatialdata.models import ShapesModel, TableModel

SHAPES_NAME = "cells"
META_COLS = ["Cell", "Well", "WellLabel", "Tile", "X", "Y", "Area"]
COUNT_COL = re.compile(r"^(?P<target>.+)\.(?P<batch>B\d+)$")
TILE_NAME = re.compile(r"^L(?P<lane>\d+)R(?P<row>\d+)C(?P<col>\d+)S(?P<side>\d+)$")
# Tile size in pixels (the maximum X/Y in the data is just below this) and the gap between tiles in the layout.
TILE_WIDTH, TILE_HEIGHT, TILE_GAP = 5472, 3648, 400


def split_columns(columns):
    counts, nuclear, unassigned, morphology = [], {}, [], []
    for col in columns:
        if col in META_COLS:
            continue
        m = COUNT_COL.match(col)
        if m is None:
            morphology.append(col)
        elif m["target"] == "Unassigned":
            unassigned.append(col)
        elif m["target"].endswith("_Nuclear"):
            nuclear[f"{m['target'][:-len('_Nuclear')]}.{m['batch']}"] = col
        else:
            counts.append(col)
    return counts, nuclear, unassigned, morphology


def add_clusters(adata):
    tmp = adata.copy()
    tmp.X = tmp.X.tocsr()
    sc.pp.filter_cells(tmp, min_counts=1)
    sc.pp.normalize_total(tmp)
    sc.pp.log1p(tmp)
    sc.pp.pca(tmp, n_comps=30)
    sc.pp.neighbors(tmp)
    sc.tl.leiden(tmp, flavor="igraph", n_iterations=2, resolution=0.5, random_state=0)
    sc.tl.umap(tmp, random_state=0)

    adata.obs["leiden"] = tmp.obs["leiden"].reindex(adata.obs_names)
    adata.obs["leiden"] = adata.obs["leiden"].cat.add_categories(["no counts"]).fillna("no counts")
    umap = np.full((adata.n_obs, 2), np.nan, dtype=np.float32)
    umap[adata.obs_names.get_indexer(tmp.obs_names)] = tmp.obsm["X_umap"]
    adata.obsm["X_umap"] = umap


def process(input_path, output_path):
    columns = pq.ParquetFile(input_path).schema_arrow.names
    count_cols, nuclear_cols, unassigned_cols, morphology_cols = split_columns(columns)
    print(f"{len(count_cols)} targets, {len(nuclear_cols)} with nuclear counts, {len(morphology_cols)} morphology features")

    meta = pq.read_table(input_path, columns=META_COLS).to_pandas()
    cell_ids = meta["Cell"].astype(str).to_numpy()

    # Layout of tiles on the flow cell grid.
    tiles = meta["Tile"].astype(str).str.extract(TILE_NAME).astype(int)
    x = meta["X"].to_numpy() + (tiles["col"].to_numpy() - 1) * (TILE_WIDTH + TILE_GAP)
    y = meta["Y"].to_numpy() + (tiles["row"].to_numpy() - 1) * (TILE_HEIGHT + TILE_GAP)
    radius = np.sqrt(meta["Area"].to_numpy() / np.pi)
    shapes = ShapesModel.parse(
        gpd.GeoDataFrame({"radius": radius}, geometry=points(np.column_stack([x, y])), index=pd.Index(cell_ids, name=None))
    )

    # Observation metadata.
    obs = pd.DataFrame(index=pd.Index(cell_ids))
    obs["cell_id"] = cell_ids
    obs["region"] = pd.Categorical([SHAPES_NAME] * len(obs))
    obs["well"] = pd.Categorical(meta["Well"].astype(str).to_numpy())
    obs["well_label"] = pd.Categorical(meta["WellLabel"].astype(str).to_numpy())
    # WellLabel is "{treatment} {minutes}", e.g., "TNF 45" or "DMEM 0".
    label_parts = meta["WellLabel"].astype(str).str.rsplit(" ", n=1, expand=True)
    obs["treatment"] = pd.Categorical(label_parts[0].to_numpy())
    minutes = label_parts[1].astype(int)
    obs["time_min"] = pd.Categorical(
        minutes.astype(str).to_numpy(), categories=[str(m) for m in sorted(minutes.unique())], ordered=True
    )
    obs["tile"] = pd.Categorical(meta["Tile"].astype(str).to_numpy())
    obs["x_in_tile"] = meta["X"].to_numpy()
    obs["y_in_tile"] = meta["Y"].to_numpy()
    obs["area"] = meta["Area"].to_numpy()
    unassigned = pq.read_table(input_path, columns=unassigned_cols).to_pandas()
    for col in unassigned_cols:
        obs[f"unassigned_{col.rsplit('.', 1)[1]}"] = unassigned[col].to_numpy(dtype=np.float32)

    # Counts table (whole cell), with nuclear counts as a layer.
    counts = pq.read_table(input_path, columns=count_cols).to_pandas().to_numpy(dtype=np.float32)
    nuclear = np.zeros_like(counts)
    nuclear_present = [c for c in count_cols if c in nuclear_cols]
    nuclear_df = pq.read_table(input_path, columns=[nuclear_cols[c] for c in nuclear_present]).to_pandas()
    for c in nuclear_present:
        nuclear[:, count_cols.index(c)] = nuclear_df[nuclear_cols[c]].to_numpy(dtype=np.float32)
    var = pd.DataFrame(
        {
            "target": [COUNT_COL.match(c)["target"] for c in count_cols],
            "batch": pd.Categorical([COUNT_COL.match(c)["batch"] for c in count_cols]),
        },
        index=pd.Index(count_cols),
    )
    counts_adata = ad.AnnData(
        X=sparse.csc_matrix(counts),
        obs=obs.copy(),
        var=var,
        layers={"nuclear": sparse.csc_matrix(nuclear)},
    )
    counts_adata.obsm["spatial"] = np.column_stack([x, y])
    add_clusters(counts_adata)

    # Morphology (cell paint) table.
    morphology = pq.read_table(input_path, columns=morphology_cols).to_pandas().to_numpy(dtype=np.float32)
    morphology_obs = obs[["cell_id", "region", "well", "well_label", "treatment", "time_min"]].copy()
    morphology_obs["leiden"] = counts_adata.obs["leiden"]
    morphology_adata = ad.AnnData(X=morphology, obs=morphology_obs, var=pd.DataFrame(index=pd.Index(morphology_cols)))

    tables = {
        name: TableModel.parse(adata, region=SHAPES_NAME, region_key="region", instance_key="cell_id")
        for name, adata in [("counts", counts_adata), ("morphology", morphology_adata)]
    }
    sdata = SpatialData(shapes={SHAPES_NAME: shapes}, tables=tables)

    if isdir(output_path):
        shutil.rmtree(output_path)
    sdata.write(output_path)
    print(sdata)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, required=True, help='Input RawCellStats .parquet file')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    process(args.input, args.output)
