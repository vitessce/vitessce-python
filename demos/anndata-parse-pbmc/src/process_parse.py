# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata==0.13.4",
#   "scanpy==1.12.6",
#   "igraph==1.0.0",
#   "leidenalg==0.12.0",
#   "pandas",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""
Load the output of the Parse Biosciences split-pipe (DGE.mtx, all_genes.csv,
cell_metadata.csv), following the Parse Scanpy tutorial
(https://support.parsebiosciences.com/hc/en-us/articles/360052794312-Scanpy-Tutorial-65k-PBMCs),
then run basic Scanpy processing (QC, normalization, HVG selection, PCA, UMAP,
Leiden clustering, marker genes). The result is written as an AnnData-Zarr store.
"""
import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.io import mmread
from vitessce.data_utils import sort_var_axis

N_MARKERS_PER_CLUSTER = 5


def read_parse(mtx_path, genes_path, cells_path):
    # In split-pipe output, the DGE.mtx matrix is cells x genes.
    X = mmread(mtx_path).tocsr().astype(np.float32)
    obs = pd.read_csv(cells_path, index_col="bc_wells")
    obs.index = obs.index.astype(str)
    obs.index.name = None
    var = pd.read_csv(genes_path)
    var = var.set_index("gene_name")
    var.index = var.index.astype(str)
    var.index.name = None
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.var_names_make_unique()
    return adata


def process(mtx_path, genes_path, cells_path, output_path):
    adata = read_parse(mtx_path, genes_path, cells_path)
    adata.obs["sample"] = adata.obs["sample"].astype("category")

    # QC metrics. Mitochondrial genes are "MT-" for human.
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], inplace=True, log1p=False)
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    adata = adata[adata.obs["pct_counts_mt"] < 20].copy()

    # Normalize to median total counts and log-transform.
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)

    sc.tl.pca(adata, mask_var="highly_variable")
    sc.pp.neighbors(adata)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, flavor="igraph", n_iterations=2, resolution=0.5, key_added="leiden")
    adata.obs["leiden"] = adata.obs["leiden"].astype(str).map(lambda c: f"Cluster {c}").astype("category")

    # Marker genes per cluster.
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers = markers.sort_values(["group", "scores"], ascending=[True, False])
    top_markers = markers.groupby("group", observed=True).head(N_MARKERS_PER_CLUSTER)["names"].unique()
    adata.var["is_marker"] = adata.var_names.isin(top_markers)

    # Mark the genes to show in the heatmap initially: the highly variable and marker genes.
    adata.var["is_heatmap_gene"] = adata.var["highly_variable"] | adata.var["is_marker"]

    # Reorder the genes axis: the heatmap genes first, ordered by hierarchical clustering,
    # followed by the remaining genes.
    heatmap_mask = adata.var["is_heatmap_gene"].to_numpy()
    heatmap_leaf_list = sort_var_axis(adata[:, heatmap_mask].X, adata.var.index.values[heatmap_mask])
    other_genes = adata.var.index.values[~heatmap_mask].tolist()
    adata = adata[:, list(heatmap_leaf_list) + other_genes].copy()

    # Vitessce can load a single gene's values efficiently from a CSC matrix.
    adata.X = sp.csc_matrix(adata.X, dtype=np.float32)

    adata.write_zarr(output_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", "--mtx", type=str, required=True, help="Input DGE.mtx file (cells x genes)")
    parser.add_argument("-g", "--genes", type=str, required=True, help="Input all_genes.csv file")
    parser.add_argument("-c", "--cells", type=str, required=True, help="Input cell_metadata.csv file")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output AnnData-Zarr store")
    args = parser.parse_args()
    process(args.mtx, args.genes, args.cells, args.output)
