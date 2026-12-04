# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
from anndata import read_h5ad
from vitessce.data_utils import (
    optimize_adata,
    to_uint8,
)


def convert_h5ad_to_zarr(input_path, output_path):
    adata = read_h5ad(input_path)

    adata.layers['X_uint8'] = to_uint8(adata.X.copy(), norm_along="global")

    # Vitessce plays nicely with csc matrices: optimize_adata converts the sparse
    # X and (with keep_sparse) the sparse layers to CSC.
    adata = optimize_adata(adata, obsm_keys=['X_umap'], varm_keys=[], layer_keys=['X_uint8'], keep_sparse=True)
    adata.write_zarr(output_path, chunks=[adata.shape[0], 10])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '-i',
        '--input',
        type=str,
        required=True,
        help='Input H5AD file'
    )
    parser.add_argument(
        '-o',
        '--output',
        type=str,
        required=True,
        help='Output Zarr store'
    )
    args = parser.parse_args()
    convert_h5ad_to_zarr(
        args.input,
        args.output
    )
