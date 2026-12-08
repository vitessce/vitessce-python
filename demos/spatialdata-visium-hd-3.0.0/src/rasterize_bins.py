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

from spatialdata import (
    read_zarr,
    rasterize_bins,
    rasterize_bins_link_table_to_labels,
)

# Prefix of the Shapes element names in this dataset.
DATASET_NAME = "Visium_HD_Mouse_Small_Intestine"
BIN_SIZES = ["016", "008", "002"]


def process(sdata_path):
    # Note: this modifies the SpatialData store in place.
    sdata = read_zarr(sdata_path)

    # Rasterize bins.
    # Reference: https://spatialdata.scverse.org/en/stable/tutorials/notebooks/notebooks/examples/technology_visium_hd.html#performant-on-the-fly-data-rasterization
    # Reference: https://github.com/vitessce/vitessce-python/blob/main/docs/notebooks/spatial_data_visium_hd.ipynb
    for bin_size in BIN_SIZES:
        table_name = f"square_{bin_size}um"
        bins_name = f"{DATASET_NAME}_square_{bin_size}um"
        labels_name = f"rasterized_{bin_size}um"
        if table_name not in sdata.tables or bins_name not in sdata.shapes:
            raise ValueError(f"Expected table {table_name} and shapes {bins_name}. Got tables {list(sdata.tables.keys())} and shapes {list(sdata.shapes.keys())}.")

        # rasterize_bins() requires a compressed sparse column (csc) matrix
        sdata.tables[table_name].X = sdata.tables[table_name].X.tocsc()
        rasterized = rasterize_bins(
            sdata,
            bins_name,
            table_name,
            "array_col",
            "array_row",
            # We want to rasterize to a Labels element, rather than an Image element.
            return_region_as_labels=True
        )
        sdata[labels_name] = rasterized
        rasterize_bins_link_table_to_labels(
            sdata,
            table_name=table_name,
            rasterized_labels_name=labels_name,
        )
        sdata.write_element(labels_name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-s', '--sdata', type=str, required=True, help='SpatialData .zarr store to modify in place')
    args = parser.parse_args()
    process(args.sdata)
