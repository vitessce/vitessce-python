# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata>=0.12,<0.13",  # anndata 0.13 (X as a None-keyed layer) breaks spatialdata 0.7.3 table validation
#   "numpy",
#   "pandas",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Prepare one SEA-AD caudate Xenium SpatialData store (combined_spatialdata_zarr) for Vitessce.

The SEA-AD store (written by spatialdata 0.4) has images/morphology_focus (DAPI, ATP1A1/CD45/E-Cadherin,
18S, AlphaSMA/Vimentin), labels, shapes (cell_boundaries, cell_circles, nucleus_boundaries),
points/transcripts, and tables/mapped_table, which annotates shapes/cell_circles and holds the
MapMyCells (CDM_*) cell type mappings at three levels. This script writes a new store with:
- images/morphology_focus and shapes/cell_boundaries (unchanged; the labels are not needed),
- tables/table: mapped_table, annotating shapes/cell_boundaries instead of cell_circles,
  with string cell IDs, categorical CDM_*_name columns, and X as CSC,
- points/transcripts_with_morton_codes: the transcripts, morton-sorted for tiled access.
"""
import argparse
import shutil
import tempfile
from os.path import isdir

import dask
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix
from spatialdata import SpatialData, read_zarr
from spatialdata.models import PointsModel, TableModel
from spatialdata.transformations import get_transformation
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

SHAPES_KEY = "cell_boundaries"
CATEGORICAL_COLUMNS = ["CDM_Neighborhood_name", "CDM_Subclass_name", "CDM_Supertype_name", "segmentation_method"]


def prepare_table(table, shapes):
    table.uns.pop("spatialdata_attrs", None)
    for key in ["mapping_config", "taxonomy_ROI", "base_filepath"]:
        table.uns.pop(key, None)
    cell_ids = table.obs["cell_id"].astype(str).to_numpy()
    table.obs["cell_id"] = cell_ids
    table.obs.index = pd.Index(cell_ids)
    table.obs["region"] = pd.Categorical([SHAPES_KEY] * table.n_obs)
    for col in CATEGORICAL_COLUMNS:
        if col in table.obs.columns:
            table.obs[col] = table.obs[col].astype(str).astype("category")
    X = table.X
    if hasattr(X, "compute"):
        X = X.compute()
    table.X = csc_matrix(X, dtype=np.float32)

    shapes.index = shapes.index.astype(str)
    shapes.index.name = None
    missing = set(cell_ids) - set(shapes.index)
    if missing:
        print(f"Warning: {len(missing)} table cells have no boundary; dropping them from the table.")
        table = table[~table.obs_names.isin(missing)].copy()
    return TableModel.parse(table, region=SHAPES_KEY, region_key="region", instance_key="cell_id")


def process(input_path, output_path):
    src = read_zarr(input_path)
    shapes = src.shapes[SHAPES_KEY]
    table = prepare_table(src.tables["mapped_table"], shapes)

    sdata = SpatialData(
        images={"morphology_focus": src.images["morphology_focus"]},
        shapes={SHAPES_KEY: shapes},
        tables={"table": table},
    )
    if isdir(output_path):
        shutil.rmtree(output_path)
    sdata.write(output_path)

    # Make the transcripts ready for tiled access in Vitessce.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - ../spatialdata-xenium-rep1/src/morton_sort_points.py
    sdata = read_zarr(output_path)
    transformations = get_transformation(src.points["transcripts"], get_all=True)
    sdata["transcripts"] = src.points["transcripts"]
    sdata = sdata_morton_sort_points(sdata, "transcripts")
    ddf = sdata_points_process_columns(sdata, "transcripts", var_name_col="feature_name", table_name="table")
    if "transform" in ddf.attrs:
        del ddf.attrs["transform"]
    sdata["transcripts_with_morton_codes"] = PointsModel.parse(
        ddf, feature_key="feature_name", instance_key="cell_id", transformations=transformations,
    )
    sdata.write_element("transcripts_with_morton_codes")
    sdata_points_modify_row_group_size(sdata, "transcripts_with_morton_codes", row_group_size=25_000)
    print(read_zarr(output_path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input SEA-AD combined_spatialdata_zarr store")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
