# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   # The Atera reader is not yet in a spatialdata-io release. Pin to a commit of the scverse
#   # `atera-reader` branch (https://github.com/scverse/spatialdata-io/pull/444, the review of #426).
#   # TODO: switch to a spatialdata-io release once Atera support is merged.
#   "spatialdata-io @ git+https://github.com/scverse/spatialdata-io@ec169cf6a75869707137e12cec8dd4781c9114f9",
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
import argparse
import shutil
import tempfile
from os.path import isdir
from pathlib import Path

import dask
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix
from spatialdata import read_zarr
from spatialdata.models import PointsModel, TableModel
from spatialdata.transformations import get_transformation
from spatialdata_io import atera
from vitessce.data_utils import (
    sdata_morton_sort_points,
    sdata_points_modify_row_group_size,
)

# Keep dask's spill/shuffle files (e.g., from the `sort_values` in `sdata_morton_sort_points`)
# in the job's temp directory (TMPDIR, set by Snakemake's `tmpdir` resource).
# This overrides any `temporary-directory` in a user-level dask config (e.g., ~/.config/dask/*.yaml),
# which may point to a directory that does not exist on the machine running the job.
dask.config.set({"temporary-directory": tempfile.gettempdir()})

# Keep transcripts with a Phred-scaled quality value of at least 20 (as 10x does for Xenium Explorer).
MIN_QV = 20


def fix_table(sdata):
    table = sdata["table"]
    attrs = table.uns["spatialdata_attrs"]
    region = attrs["region"]
    instance_key = attrs["instance_key"]

    # Use string cell IDs for both the table index and the shapes index,
    # so that Vitessce can align the shapes with the table rows
    # (and to avoid int64 arrays, which Zarr.js/JavaScript handles poorly).
    cell_ids = table.obs[instance_key].astype(str).to_numpy()
    table.obs[instance_key] = cell_ids
    table.obs.index = pd.Index(cell_ids)
    table.obs.index.name = None
    for shapes_key in ["cell_boundaries", "nucleus_boundaries"]:
        if shapes_key in sdata.shapes:
            gdf = sdata.shapes[shapes_key]
            gdf.index = gdf.index.astype(str)
            gdf.index.name = None

    # Use gene symbols as the var index (for display in Vitessce, and for transcript gene codes).
    table.var["feature_id"] = table.var.index.astype(str)
    table.var.index = pd.Index(table.var["feature_name"].astype(str).to_numpy())
    table.var_names_make_unique()

    # The reader loads X lazily, as CSR chunks. Vitessce loads one gene (column) at a time,
    # which is efficient for CSC (or dense, column-chunked) matrices but not for CSR.
    X = table.X
    if hasattr(X, "compute"):
        X = X.compute()
    table.X = csc_matrix(X, dtype=np.float32)

    # Categorical columns for Vitessce cell sets.
    def is_cluster_col(col):
        return col.startswith(("leiden", "graphclust", "gene_expression_graphclust"))

    def is_annotation_col(col):
        return "azimuth" in col.lower() and not col.endswith(("_score", "_confidence"))

    for col in table.obs.columns:
        if is_cluster_col(col) or is_annotation_col(col):
            table.obs[col] = table.obs[col].astype(str).astype("category")

    # The clustering and annotation column names differ between Atera Onboard Analysis versions,
    # so add standardized copies for the Vitessce configuration:
    # obs/cell_type (the finest Azimuth annotation) and obs/cluster (Leiden resolution 1.0 if present).
    annotation_cols = [c for c in table.obs.columns if is_annotation_col(c)]
    cluster_cols = [c for c in table.obs.columns if is_cluster_col(c)]
    print(f"Annotation columns: {annotation_cols}; cluster columns: {cluster_cols}")
    if annotation_cols:
        fine = [c for c in annotation_cols if "fine" in c] or [c for c in annotation_cols if "l3" in c or "l2" in c] or annotation_cols[-1:]
        table.obs["cell_type"] = table.obs[fine[0]]
    else:
        table.obs["cell_type"] = pd.Categorical(["Unannotated"] * table.n_obs)
    if cluster_cols:
        preferred = [c for c in cluster_cols if c == "leiden_res_1.0"] or cluster_cols
        table.obs["cluster"] = table.obs[preferred[0]]
    else:
        table.obs["cluster"] = pd.Categorical(["Unclustered"] * table.n_obs)

    del sdata["table"]
    table.uns.pop("spatialdata_attrs", None)
    sdata["table"] = TableModel.parse(table, region=region, region_key=attrs["region_key"], instance_key=instance_key)


def add_morton_sorted_points(sdata, points_key, morton_key):
    transformations = get_transformation(sdata[points_key], get_all=True)

    ddf = sdata[points_key]
    ddf = ddf[ddf["quality_score"] >= MIN_QV]
    ddf.attrs.pop("transform", None)
    sdata[points_key] = PointsModel.parse(ddf, feature_key="feature_name", transformations=transformations)

    sdata = sdata_morton_sort_points(sdata, points_key)
    ddf = sdata[points_key]

    # Index of each transcript's gene into table.var.index (-1 if absent).
    # Computed from the categorical codes (vectorized), rather than with
    # vitessce.data_utils.sdata_points_process_columns, which does a Python-level
    # lookup per row (too slow for the ~1 billion transcripts of a whole-transcriptome dataset).
    var_index = sdata["table"].var["feature_name"].astype(str)
    categories = pd.Index(ddf["feature_name"].cat.categories.astype(str))
    cat_to_var = np.append(pd.Index(var_index).get_indexer(categories), -1).astype(np.int32)

    def add_codes(pdf):
        codes = pdf["feature_name"].cat.codes.to_numpy()
        pdf = pdf.copy()
        # Code -1 (missing category) maps to the last element (-1).
        pdf["feature_name_codes"] = cat_to_var[codes]
        return pdf

    meta = ddf._meta.copy()
    meta["feature_name_codes"] = np.array([], dtype=np.int32)
    ddf = ddf.map_partitions(add_codes, meta=meta)

    # Dictionary-encoded (categorical) columns must be the rightmost columns.
    cols = [c for c in ddf.columns if c != "feature_name"] + ["feature_name"]
    ddf = ddf[cols]
    if "transform" in ddf.attrs:
        del ddf.attrs["transform"]

    sdata[morton_key] = PointsModel.parse(
        ddf, feature_key="feature_name", instance_key="cell_id", transformations=transformations
    )
    sdata.write_element(morton_key)
    sdata_points_modify_row_group_size(sdata, morton_key, row_group_size=25_000)


def find_bundle_dir(path):
    # The output bundle files may be at the top level of the zip file, or within a single directory.
    path = Path(path)
    if (path / "experiment.spatial").exists():
        return path
    subdirs = [d for d in path.iterdir() if d.is_dir() and (d / "experiment.spatial").exists()]
    if len(subdirs) == 1:
        return subdirs[0]
    raise FileNotFoundError(f"Could not find an Atera output bundle (experiment.spatial) in {path}")


def process(bundle_path, output_path, include_transcripts):
    sdata = atera(
        find_bundle_dir(bundle_path),
        cells_table=True,
        cells_boundaries=True,
        nucleus_boundaries=True,
        # Vitessce uses the boundary polygons, so skip the full-resolution label rasters
        # (as large as the morphology image).
        cells_labels=False,
        nucleus_labels=False,
        transcripts=include_transcripts,
        morphology_images=True,
        morphology_3d_images=False,
        # Write a multiscale image for Vitessce.
        image_models_kwargs={"scale_factors": [2, 2, 2, 2, 2, 2], "chunks": (1, 4096, 4096)},
    )
    fix_table(sdata)

    # Write everything except the transcripts first.
    points = dict(sdata.points)
    for key in points:
        del sdata.points[key]
    if isdir(output_path):
        shutil.rmtree(output_path)
    sdata.write(output_path)

    if include_transcripts:
        sdata = read_zarr(output_path)
        sdata["transcripts"] = points["transcripts"]
        add_morton_sorted_points(sdata, "transcripts", "transcripts_with_morton_codes")

    print(read_zarr(output_path))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, required=True, help='Unzipped Atera output bundle directory')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    parser.add_argument('--no-transcripts', action='store_true', help='Do not include the transcripts Points element')
    args = parser.parse_args()
    process(args.input, args.output, not args.no_transcripts)
