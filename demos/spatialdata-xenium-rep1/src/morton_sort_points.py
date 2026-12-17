# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 table validation rejects.
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
import shutil
import tempfile
from os.path import join, isdir

import dask
from spatialdata import read_zarr
from spatialdata.models import PointsModel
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


def process(sdata_path):
    # Note: this modifies the SpatialData store in place.

    # This Xenium dataset has an AnnData "raw" element.
    # Reference: https://github.com/giovp/spatialdata-sandbox/issues/55
    raw_dir = join(sdata_path, "tables", "table", "raw")
    if isdir(raw_dir):
        shutil.rmtree(raw_dir)

    sdata = read_zarr(sdata_path)

    # Make the points ready for tiled access.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - https://github.com/vitessce/vitessce-python/blob/main/docs/notebooks/spatial_data_xenium_morton.ipynb
    transformations = sdata['transcripts'].attrs['transform']

    sdata = sdata_morton_sort_points(sdata, "transcripts")

    # Add feature_index column to dataframe, and reorder columns so that feature_name (dict column) is the rightmost column.
    ddf = sdata_points_process_columns(sdata, "transcripts", var_name_col="feature_name", table_name="table")

    del ddf.attrs['transform']
    sdata["transcripts_with_morton_codes"] = PointsModel.parse(ddf, feature_key="feature_name", instance_key="cell_id", transformations=transformations)
    sdata.write_element("transcripts_with_morton_codes")

    sdata_points_modify_row_group_size(sdata, "transcripts_with_morton_codes", row_group_size=25_000)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-s', '--sdata', type=str, required=True, help='SpatialData .zarr store to modify in place')
    args = parser.parse_args()
    process(args.sdata)
