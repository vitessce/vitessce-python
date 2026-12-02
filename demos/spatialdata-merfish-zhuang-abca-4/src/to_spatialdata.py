# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata>=0.12,<0.13",  # anndata 0.13 (X as a None-keyed layer) breaks spatialdata 0.7.3 table validation
#   "pandas",
#   "geopandas",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
import shutil
from os.path import isdir

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point
from spatialdata import SpatialData
from spatialdata.models import ShapesModel, TableModel
from spatialdata.transformations import Identity
from vitessce.data_utils import optimize_adata

# The Allen Brain Cell (ABC) Atlas does not distribute cell segmentations for the
# Zhuang MERFISH datasets, only per-cell centroids. We represent each cell as a circle.
# Approximate cell radius in micrometers (the centroid coordinates are in millimeters).
CELL_RADIUS_UM = 5.0

# Gap (in micrometers) between brain sections when laying them out side by side.
SECTION_GAP_UM = 500.0

ANNOTATION_COLS = ["neurotransmitter", "class", "subclass", "supertype", "cluster"]


def process(expression_path, metadata_path, output_path):
    # Raw counts (dense matrix, cells x 1,122 genes).
    adata = ad.read_h5ad(expression_path)

    # Use gene symbols as the var index (for display in Vitessce).
    adata.var["gene_identifier"] = adata.var.index.astype(str)
    adata.var.index = pd.Index(adata.var["gene_symbol"].astype(str).values)
    adata.var_names_make_unique()
    adata.var = adata.var[["gene_identifier"]]

    obs = pd.read_csv(metadata_path, index_col="cell_label", dtype={"cell_label": str})
    # Keep only cells with both expression and metadata.
    shared = adata.obs_names.intersection(obs.index)
    adata = adata[shared, :].copy()
    obs = obs.loc[shared]

    for col in ANNOTATION_COLS + ["brain_section_label"]:
        obs[col] = obs[col].fillna("NA").astype(str).astype("category")

    # Coordinates in the ABC atlas are in millimeters, in a per-section reconstructed space.
    # Convert to micrometers, and lay out the sections side by side
    # (ordered by their z position along the anterior-posterior axis) so they do not overlap.
    x_um = obs["x"].to_numpy() * 1000.0
    y_um = obs["y"].to_numpy() * 1000.0
    section_order = (
        obs.groupby("brain_section_label", observed=True)["z"].mean().sort_values().index.tolist()
    )
    offsets = {}
    cur_x = 0.0
    for section in section_order:
        mask = (obs["brain_section_label"] == section).to_numpy()
        sec_min = x_um[mask].min()
        sec_max = x_um[mask].max()
        offsets[section] = cur_x - sec_min
        cur_x += (sec_max - sec_min) + SECTION_GAP_UM
    x_offset = obs["brain_section_label"].astype(str).map(offsets).to_numpy()
    x_layout = x_um + x_offset
    y_layout = y_um - y_um.min()

    obs["x_layout_um"] = x_layout
    obs["y_layout_um"] = y_layout

    # Per-category colors from the ABC atlas, stored in uns (as scanpy does) for reference.
    uns = {}
    for col in ANNOTATION_COLS:
        color_col = f"{col}_color"
        if color_col in obs.columns:
            color_map = obs.groupby(col, observed=True)[color_col].first()
            uns[f"{col}_colors"] = [
                (color_map.get(c) if isinstance(color_map.get(c), str) else "#808080")
                for c in obs[col].cat.categories
            ]

    keep_cols = [
        "brain_section_label", "donor_label", "donor_sex",
        "x", "y", "z", "x_layout_um", "y_layout_um",
        "subclass_confidence_score", "cluster_confidence_score",
    ] + ANNOTATION_COLS
    obs = obs[keep_cols]
    adata.obs = obs
    adata.obsm["spatial"] = np.column_stack([x_layout, y_layout])

    adata = optimize_adata(
        adata,
        obs_cols=keep_cols,
        obsm_keys=["spatial"],
        var_cols=["gene_identifier"],
        layer_keys=[],
        optimize_X=True,
    )
    adata.uns.update(uns)

    # Shapes: one circle per cell.
    cell_ids = adata.obs_names.astype(str)
    circles = gpd.GeoDataFrame(
        {"radius": np.full(adata.n_obs, CELL_RADIUS_UM, dtype=np.float32)},
        geometry=[Point(x, y) for x, y in zip(x_layout, y_layout)],
        index=pd.Index(cell_ids, name="cell_id"),
    )
    shapes = ShapesModel.parse(circles, transformations={"global": Identity()})

    # Table annotating the circles.
    adata.obs["region"] = pd.Categorical(["cell_circles"] * adata.n_obs)
    adata.obs["cell_id"] = cell_ids
    table = TableModel.parse(adata, region="cell_circles", region_key="region", instance_key="cell_id")

    sdata = SpatialData(shapes={"cell_circles": shapes}, tables={"table": table})

    if isdir(output_path):
        shutil.rmtree(output_path)
    sdata.write(output_path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-e', '--expression', type=str, required=True, help='Raw counts .h5ad file from the ABC atlas')
    parser.add_argument('-m', '--metadata', type=str, required=True, help='cell_metadata_with_cluster_annotation.csv')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    process(args.expression, args.metadata, args.output)
