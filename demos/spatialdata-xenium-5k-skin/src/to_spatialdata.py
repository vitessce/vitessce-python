# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "spatialdata-io==0.7.2",
#   "anndata>=0.12,<0.13",  # anndata 0.13 (X as a None-keyed layer) breaks spatialdata 0.7.3 table validation
#   "zarr",
#   "numpy",
#   "pandas",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert a Xenium Onboard Analysis output directory to a SpatialData store for Vitessce.

- Reads the run with spatialdata-io's xenium reader (cell and nucleus boundaries, transcripts,
  the morphology_focus image, and the cell-by-gene table; no label rasters).
- Re-parses the table so that it annotates shapes/cell_boundaries (string cell IDs on both),
  stores X as CSC, and adds the Xenium Onboard Analysis clusterings from analysis.zarr.zip
  (graph-based and k-means) as categorical obs columns, when present.
- Adds a morton-sorted copy of the transcripts (quality value >= 20) for tiled access.
"""
import argparse
import shutil
import tempfile
import zipfile
from os.path import isdir, isfile, join

import dask
import numpy as np
import pandas as pd
import zarr
from scipy.sparse import csc_matrix
from spatialdata import read_zarr
from spatialdata.models import PointsModel, TableModel
from spatialdata.transformations import get_transformation
from spatialdata_io import xenium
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
# Keep transcripts with a Phred-scaled quality value of at least 20 (as 10x does for Xenium Explorer).
MIN_QV = 20


def read_clusterings(xenium_dir, cell_ids):
    """Read the cell groupings of analysis.zarr.zip as {name: categorical aligned to cell_ids}.

    analysis.zarr.zip has a cell_groups group whose attributes list grouping_names and group_names;
    cell_groups/<i> stores a CSR matrix (groups x cells; indices are cell positions in cells.zarr.zip order,
    which is the cells.parquet order).
    """
    path = join(xenium_dir, "analysis.zarr.zip")
    if not isfile(path):
        return {}
    result = {}
    with tempfile.TemporaryDirectory() as tmp_dir:
        with zipfile.ZipFile(path) as zf:
            zf.extractall(tmp_dir)
        root = zarr.open_group(tmp_dir, mode="r")
        groups = root["cell_groups"]
        attrs = dict(groups.attrs)
        for i, name in enumerate(attrs["grouping_names"]):
            group_names = attrs["group_names"][i]
            indices = np.asarray(groups[str(i)]["indices"][:])
            indptr = np.asarray(groups[str(i)]["indptr"][:])
            labels = np.full(len(cell_ids), "Unassigned", dtype=object)
            for g, group_name in enumerate(group_names):
                labels[indices[indptr[g]:indptr[g + 1]]] = str(group_name)
            result[name] = pd.Categorical(labels, categories=[str(g) for g in group_names] + ["Unassigned"])
    return result


def fix_table(sdata, xenium_dir):
    table = sdata["table"]
    attrs = table.uns.pop("spatialdata_attrs")
    instance_key = attrs["instance_key"]

    cell_ids = table.obs[instance_key].astype(str).to_numpy()
    clusterings = read_clusterings(xenium_dir, cell_ids)
    for name, labels in clusterings.items():
        table.obs[name.replace(" ", "_").lower()] = labels

    table.obs[instance_key] = cell_ids
    table.obs.index = pd.Index(cell_ids)
    table.obs["region"] = pd.Categorical([SHAPES_KEY] * table.n_obs)
    for shapes_key in ["cell_boundaries", "nucleus_boundaries", "cell_circles"]:
        if shapes_key in sdata.shapes:
            gdf = sdata.shapes[shapes_key]
            gdf.index = gdf.index.astype(str)
            gdf.index.name = None
    if "cell_circles" in sdata.shapes:
        del sdata.shapes["cell_circles"]

    X = table.X
    if hasattr(X, "compute"):
        X = X.compute()
    table.X = csc_matrix(X, dtype=np.float32)

    del sdata["table"]
    sdata["table"] = TableModel.parse(table, region=SHAPES_KEY, region_key="region", instance_key=instance_key)
    return list(clusterings.keys())


def add_morton_sorted_points(sdata, points_key, morton_key):
    transformations = get_transformation(sdata[points_key], get_all=True)
    ddf = sdata[points_key]
    if "qv" in ddf.columns:
        ddf = ddf[ddf["qv"] >= MIN_QV]
    ddf.attrs.pop("transform", None)
    sdata[points_key] = PointsModel.parse(ddf, feature_key="feature_name", instance_key="cell_id", transformations=transformations)

    sdata = sdata_morton_sort_points(sdata, points_key)
    ddf = sdata_points_process_columns(sdata, points_key, var_name_col="feature_name", table_name="table")
    if "transform" in ddf.attrs:
        del ddf.attrs["transform"]
    sdata[morton_key] = PointsModel.parse(ddf, feature_key="feature_name", instance_key="cell_id", transformations=transformations)
    sdata.write_element(morton_key)
    sdata_points_modify_row_group_size(sdata, morton_key, row_group_size=25_000)


def process(xenium_dir, output_path):
    sdata = xenium(
        xenium_dir,
        cells_boundaries=True,
        nucleus_boundaries=True,
        cells_as_circles=False,
        cells_labels=False,
        nucleus_labels=False,
        transcripts=True,
        morphology_focus=True,
        morphology_mip=False,
        cells_table=True,
        aligned_images=False,
    )
    clusterings = fix_table(sdata, xenium_dir)
    print(f"Clusterings from analysis.zarr.zip: {clusterings}")

    # Write everything except the transcripts first.
    points = dict(sdata.points)
    for key in points:
        del sdata.points[key]
    if isdir(output_path):
        shutil.rmtree(output_path)
    sdata.write(output_path)

    sdata = read_zarr(output_path)
    sdata["transcripts"] = points["transcripts"]
    add_morton_sorted_points(sdata, "transcripts", "transcripts_with_morton_codes")
    print(read_zarr(output_path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Xenium output directory")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
