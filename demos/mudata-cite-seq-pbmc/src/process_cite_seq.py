# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata==0.13.4",
#   "mudata==0.4.1",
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
Build a MuData object (modalities "rna" and "prot") from a 10x Genomics
Cell Ranger filtered_feature_bc_matrix.h5 file containing both
"Gene Expression" and "Antibody Capture" features (CITE-seq-style
antibody-derived tags), following
https://huggingface.co/datasets/broadinstitute/Celldega_Supporting_Data/blob/main/Flex_16k_PBMC_CITE-seq/Flex_16k_PBMC_CITE-seq_Pre-process.ipynb

Then run basic processing:
- RNA: QC, normalization, HVG selection, PCA, UMAP, Leiden clustering, marker genes.
- Protein: CLR normalization, PCA, UMAP (excluding isotype controls).

The result is written as a MuData-Zarr store, so that Vitessce can load each
modality as an AnnData-Zarr store via the sub-paths mod/rna and mod/prot.
"""
import argparse
import warnings

import mudata as md
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from vitessce.data_utils import (
    to_dense,
    sort_var_axis,
)

N_MARKERS_PER_CLUSTER = 5

# Flex barcodes are the 16-nt cell barcode + the 10-nt probe barcode of the sample.
# Probe barcode -> sample name, from the per-sample outputs of the same 10x run
# (as listed in the Celldega pre-processing notebook referenced above).
PROBE_BARCODES = {
    "AGCCCGAACT": "C-A01",
    "AGCCCTGCAT": "C-B01",
    "ATGACACGCT": "C-C01",
    "GATATCTGGA": "C-D01",
}


def clr(X):
    """
    Centered log-ratio normalization of ADT counts, computed per protein across cells
    (as in Seurat NormalizeData(normalization.method = "CLR", margin = 2)).
    """
    X = np.asarray(to_dense(X), dtype=np.float64)
    log_X = np.log1p(X)
    geo_mean = np.exp(log_X.mean(axis=0, keepdims=True))
    return np.log1p(X / geo_mean).astype(np.float32)


def process_rna(rna):
    rna.var["mt"] = rna.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(rna, qc_vars=["mt"], inplace=True, log1p=False)
    sc.pp.filter_genes(rna, min_cells=3)
    sc.pp.normalize_total(rna)
    sc.pp.log1p(rna)
    sc.pp.highly_variable_genes(rna, n_top_genes=2000)
    sc.tl.pca(rna, mask_var="highly_variable")
    sc.pp.neighbors(rna)
    sc.tl.umap(rna)
    sc.tl.leiden(rna, flavor="igraph", n_iterations=2, resolution=0.5, key_added="leiden")
    rna.obs["leiden"] = rna.obs["leiden"].astype(str).map(lambda c: f"Cluster {c}").astype("category")

    # Marker genes per cluster.
    sc.tl.rank_genes_groups(rna, groupby="leiden", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(rna, group=None)
    markers = markers.sort_values(["group", "scores"], ascending=[True, False])
    top_markers = markers.groupby("group", observed=True).head(N_MARKERS_PER_CLUSTER)["names"].unique()
    rna.var["is_marker"] = rna.var_names.isin(top_markers)

    # Mark the genes to show in the heatmap initially: the highly variable and marker genes.
    rna.var["is_heatmap_gene"] = rna.var["highly_variable"] | rna.var["is_marker"]

    # Reorder the genes axis: the heatmap genes first, ordered by hierarchical clustering,
    # followed by the remaining genes.
    heatmap_mask = rna.var["is_heatmap_gene"].to_numpy()
    heatmap_leaf_list = sort_var_axis(rna[:, heatmap_mask].X, rna.var.index.values[heatmap_mask])
    other_genes = rna.var.index.values[~heatmap_mask].tolist()
    rna = rna[:, list(heatmap_leaf_list) + other_genes].copy()

    # Vitessce can load a single gene's values efficiently from a CSC matrix.
    rna.X = sp.csc_matrix(rna.X, dtype=np.float32)
    return rna


def process_prot(prot):
    prot.X = clr(prot.X)
    prot.var["highly_variable"] = ~prot.var["isotype_control"]
    sc.tl.pca(prot, mask_var="highly_variable", n_comps=30)
    sc.pp.neighbors(prot)
    sc.tl.umap(prot)
    return prot


def process(input_path, output_path):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Variable names are not unique")
        adata = sc.read_10x_h5(input_path, gex_only=False)

    adata.obs["sample"] = pd.Categorical(adata.obs_names.str[16:26].map(PROBE_BARCODES))

    is_protein = (adata.var["feature_types"] == "Antibody Capture").to_numpy()
    rna = adata[:, ~is_protein].copy()
    prot = adata[:, is_protein].copy()
    rna.var_names_make_unique()

    # Proteins keep their TotalSeq antibody name (unique) as the index,
    # with the antibody target in var["target"].
    prot.var["target"] = prot.var["gene_ids"].astype(str)
    prot.var["isotype_control"] = prot.var_names.str.contains("isotype", case=False)

    # Cell QC based on RNA; apply the same cell filter to both modalities.
    sc.pp.calculate_qc_metrics(rna, inplace=True, log1p=False)
    keep = rna.obs["n_genes_by_counts"].to_numpy() >= 200
    rna = rna[keep].copy()
    prot = prot[keep].copy()

    rna = process_rna(rna)
    prot = process_prot(prot)

    # Share the RNA-based clusters and UMAP with the protein modality,
    # so that both modalities can be visualized on the same embedding.
    prot.obs["leiden"] = rna.obs["leiden"]
    prot.obsm["X_umap_rna"] = rna.obsm["X_umap"]
    rna.obsm["X_umap_prot"] = prot.obsm["X_umap"]

    obs_cols = ["leiden", "sample"]

    mdata = md.MuData({"rna": rna, "prot": prot})
    mdata.obs = rna.obs[obs_cols].copy()
    # Chunk X by feature so that Vitessce can load one protein column at a time
    # (the RNA X is a sparse CSC matrix, from which Vitessce can load one gene column at a time).
    mdata.write_zarr(output_path, chunks=(mdata.n_obs, 10))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input 10x filtered_feature_bc_matrix.h5 (GEX + Antibody Capture)")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output MuData-Zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
