# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata",
#   "numpy",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
from anndata import read_h5ad
from scipy.sparse import issparse


def convert_h5ad_to_zarr(input_path, output_path):
    adata = read_h5ad(input_path)

    adata.var['is_gene_expression'] = adata.var['feature_types'] == 'Gene Expression'
    adata.var['is_antibody_capture'] = adata.var['feature_types'] == 'Antibody Capture'

    # Store the expression matrix of each feature type separately, so that each can be
    # loaded with a `featureFilterPath` pointing to the corresponding var column.
    # Vitessce can load a single feature's values efficiently from a CSC matrix.
    def to_csc(X):
        return X.tocsc() if issparse(X) else X

    adata.obsm['X_gene_expression'] = to_csc(adata[:, adata.var['is_gene_expression']].X)
    adata.obsm['X_antibody_capture'] = to_csc(adata[:, adata.var['is_antibody_capture']].X)
    adata.X = to_csc(adata.X)

    adata.write_zarr(output_path)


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
