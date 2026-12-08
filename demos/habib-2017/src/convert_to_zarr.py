# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
from anndata import read_h5ad
from scipy.sparse import issparse
from vitessce.data_utils import sort_var_axis


def convert_h5ad_to_zarr(input_path, output_path):
    adata = read_h5ad(input_path)

    # Reorder the genes axis: the highly variable genes first, ordered by
    # hierarchical clustering, followed by the remaining genes.
    hvg_mask = adata.var['highly_variable'].to_numpy()
    hvg_leaf_list = sort_var_axis(adata[:, hvg_mask].X, adata.var.index.values[hvg_mask])
    other_genes = adata.var.index.values[~hvg_mask].tolist()
    adata = adata[:, list(hvg_leaf_list) + other_genes].copy()

    # Vitessce can load a single gene's values efficiently from a CSC matrix.
    if issparse(adata.X):
        adata.X = adata.X.tocsc()

    # Chunk X by gene so that Vitessce can load one gene column at a time (if X is dense).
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
