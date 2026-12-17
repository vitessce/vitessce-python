# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata==0.13.4",
#   "scanpy==1.12.6",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Prepare the CELLxGENE fetal lung T/NK/ILC h5ad for Vitessce and write it as AnnData-Zarr.

The CELLxGENE file already has log-normalized expression in X (raw counts in .raw),
the authors' cell type annotations (obs/new_celltype), and a UMAP (obsm/X_umap). This script:
- uses gene symbols (var/feature_name) as the var index, instead of Ensembl IDs;
- stores the raw counts as layers/counts (and drops .raw);
- marks the top marker genes of each annotated cell type (var/is_marker),
  reordered by hierarchical clustering, for the initial heatmap genes;
- stores X as CSC, so that Vitessce can load one gene at a time.
"""
import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from vitessce.data_utils import sort_var_axis

N_MARKERS_PER_GROUP = 5
OBS_COLUMNS = ["new_celltype", "cell_type", "leiden", "batch", "dissection", "chemistry", "phase", "donor_id", "development_stage", "n_counts", "n_genes", "percent_mito"]


def process(input_path, output_path):
    adata = ad.read_h5ad(input_path)

    counts = adata.raw.X.copy()
    adata = ad.AnnData(
        X=sp.csr_matrix(adata.X, dtype=np.float32),
        obs=adata.obs[[c for c in OBS_COLUMNS if c in adata.obs.columns]].copy(),
        var=pd.DataFrame({"gene_id": adata.var_names.to_numpy()}, index=pd.Index(adata.var["feature_name"].astype(str).to_numpy())),
        obsm={"X_umap": np.asarray(adata.obsm["X_umap"], dtype=np.float32)},
        layers={"counts": sp.csr_matrix(counts, dtype=np.float32)},
    )
    adata.var_names_make_unique()
    for col in adata.obs.columns:
        if adata.obs[col].dtype == object or isinstance(adata.obs[col].dtype, pd.CategoricalDtype):
            adata.obs[col] = adata.obs[col].astype(str).astype("category")

    # Marker genes of each annotated cell type (X is already log-normalized).
    adata.uns["log1p"] = {"base": None}
    sc.tl.rank_genes_groups(adata, groupby="new_celltype", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers = markers.sort_values(["group", "scores"], ascending=[True, False])
    top_markers = markers.groupby("group", observed=True).head(N_MARKERS_PER_GROUP)["names"].unique()
    adata.var["is_marker"] = adata.var_names.isin(top_markers)
    del adata.uns["rank_genes_groups"]
    del adata.uns["log1p"]

    # The marker genes first, ordered by hierarchical clustering, then the remaining genes.
    marker_mask = adata.var["is_marker"].to_numpy()
    leaf_list = sort_var_axis(adata[:, marker_mask].X, adata.var.index.values[marker_mask])
    adata = adata[:, list(leaf_list) + adata.var.index.values[~marker_mask].tolist()].copy()

    adata.X = sp.csc_matrix(adata.X, dtype=np.float32)
    adata.write_zarr(output_path)
    print(adata)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input CELLxGENE .h5ad file")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output AnnData-Zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
