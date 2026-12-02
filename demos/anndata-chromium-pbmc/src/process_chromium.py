# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata==0.13.4",
#   "scanpy==1.12.6",
#   "igraph==1.0.0",
#   "leidenalg==0.12.0",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""
Basic Scanpy processing of a 10x Chromium filtered_feature_bc_matrix.h5 file,
following https://github.com/broadinstitute/celldega/blob/main/notebooks/Chromium_pre-process.ipynb
(QC, normalization, HVG selection, PCA, UMAP, Leiden clustering)
plus marker gene detection. The result is written as an AnnData-Zarr store
optimized for Vitessce.
"""
import argparse

import numpy as np
import scanpy as sc
from vitessce.data_utils import (
    to_dense,
    to_uint8,
    sort_var_axis,
    optimize_adata,
)

N_MARKERS_PER_CLUSTER = 5


def process(input_path, output_path):
    adata = sc.read_10x_h5(input_path)
    adata.var_names_make_unique()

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

    # Store an expression matrix with only the highly variable and marker genes.
    adata = adata[:, adata.var["highly_variable"] | adata.var["is_marker"]].copy()
    adata.X = np.asarray(to_dense(adata.X), dtype=np.float32)

    # Reorder the genes axis after hierarchical clustering.
    leaf_list = sort_var_axis(adata.X, adata.var.index.values)
    adata = adata[:, leaf_list].copy()

    # Store expression matrix as uint8 (scaled per gene) for the heatmap.
    adata.layers["X_uint8"] = to_uint8(adata.X, norm_along="var")

    adata = optimize_adata(
        adata,
        obs_cols=["leiden", "n_genes_by_counts", "total_counts", "pct_counts_mt"],
        obsm_keys=["X_umap", "X_pca"],
        var_cols=["gene_ids", "highly_variable", "is_marker"],
        layer_keys=["X_uint8"],
    )
    # Chunk X by gene so that Vitessce can load one gene column at a time.
    adata.write_zarr(output_path, chunks=(adata.n_obs, 10))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input 10x filtered_feature_bc_matrix.h5 file")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output AnnData-Zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
