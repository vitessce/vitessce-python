# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scanpy",
#   "scikit-misc",
#   "igraph",
#   "numpy",
#   "pandas",
#   "scipy",
# ]
# ///
"""Add log-normalized expression, highly variable genes, Leiden clusters, and a UMAP
to the table of the Visium CytAssist SpatialData store, and write a copy of the store.

The sandbox table (tables/table, 4,992 spots x 18,085 genes) stores raw counts (CSR) for all spots
on the array (obs/in_tissue marks the spots under tissue). The written table has:
- X: log-normalized expression, as CSC (Vitessce loads one gene at a time).
- layers/counts: the raw counts.
- var/highly_variable: the top N_TOP_GENES genes (Seurat v3, on the counts).
- obs/leiden (spots under tissue; "Off tissue" otherwise) and obsm/X_umap.
"""
import argparse

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from spatialdata import read_zarr

N_TOP_GENES = 500


def process(input_path, output_path):
    sdata = read_zarr(input_path)
    table = sdata.tables["table"]

    table.X = sparse.csr_matrix(table.X, dtype=np.float32)
    table.layers["counts"] = table.X.copy()
    sc.pp.highly_variable_genes(table, layer="counts", n_top_genes=N_TOP_GENES, flavor="seurat_v3")
    sc.pp.normalize_total(table, target_sum=1e4)
    sc.pp.log1p(table)

    in_tissue = table.obs["in_tissue"].astype(int).to_numpy() == 1
    sub = table[in_tissue].copy()
    sc.pp.pca(sub, n_comps=30, mask_var="highly_variable")
    sc.pp.neighbors(sub)
    sc.tl.umap(sub, random_state=0)
    sc.tl.leiden(sub, resolution=0.8, flavor="igraph", n_iterations=2, random_state=0)
    categories = [f"Cluster {c}" for c in sorted(sub.obs["leiden"].unique(), key=int)] + ["Off tissue"]
    leiden = pd.Series(["Off tissue"] * table.n_obs, index=table.obs_names)
    leiden[sub.obs_names] = [f"Cluster {c}" for c in sub.obs["leiden"]]
    table.obs["leiden"] = pd.Categorical(leiden.to_numpy(), categories=categories)
    umap = np.zeros((table.n_obs, 2), dtype=np.float32)
    umap[in_tissue] = sub.obsm["X_umap"]
    table.obsm["X_umap"] = umap

    table.X = sparse.csc_matrix(table.X, dtype=np.float32)
    table.var = table.var[["gene_ids", "highly_variable"]].copy()
    for key in ["hvg", "log1p"]:
        table.uns.pop(key, None)

    sdata.write(output_path, overwrite=True)
    print(sdata)
    print(sdata.tables["table"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input SpatialData .zarr store")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
