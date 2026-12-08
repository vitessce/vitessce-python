# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scanpy",
#   "scikit-misc",
#   "numpy",
#   "scipy",
# ]
# ///
"""Add log-normalized expression and highly variable gene (HVG) annotations to the Visium SpatialData table.

The sandbox table stores raw counts (CSR) for the spots of both sections.
This script writes a copy of the store in which the table has:
- X: log-normalized expression of all genes, as CSC, so that Vitessce can load a single gene's values efficiently.
- layers/counts: the raw counts.
- var/highly_variable: the top N_TOP_GENES genes (Seurat v3 flavor, computed on the counts).
  Vitessce uses this column as the `initialFeatureFilterPath`, so that the heatmap
  initially loads only the highly variable genes.
"""
import argparse

import numpy as np
import scanpy as sc
from scipy import sparse
from spatialdata import read_zarr

N_TOP_GENES = 500


def process(input_path, output_path):
    sdata = read_zarr(input_path)
    table = sdata.tables["table"]

    sc.pp.highly_variable_genes(table, n_top_genes=N_TOP_GENES, flavor="seurat_v3")

    table.X = sparse.csr_matrix(table.X, dtype=np.float32)
    table.layers["counts"] = table.X.tocsc()
    sc.pp.normalize_total(table, target_sum=1e4)
    sc.pp.log1p(table)
    table.X = sparse.csc_matrix(table.X, dtype=np.float32)
    table.var = table.var[["highly_variable"]].copy()
    table.uns.pop("hvg", None)
    table.uns.pop("log1p", None)

    sdata.write(output_path, overwrite=True)
    print(sdata)
    print(sdata.tables["table"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input SpatialData .zarr store")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
