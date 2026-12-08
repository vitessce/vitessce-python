# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "scanpy==1.12.6",
#   "anndata==0.13.4",
#   "mudata==0.4.1",
#   "scikit-learn==1.9.1",
#   "igraph",
#   "leidenalg",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Process the 10x Genomics PBMC Multiome (RNA + ATAC) dataset.

Inputs (Cell Ranger ARC 2.0.0 outputs):
  - filtered_feature_bc_matrix.h5 (genes and peaks for the same nuclei)
  - atac_peak_annotation.tsv (peak -> nearest gene)
  - per_barcode_metrics.csv (ATAC QC metrics)

Outputs:
  - A MuData-Zarr store with two modalities (sharing the same obs index/order):
      mod/rna:  log-normalized gene expression (dense, chunked), RNA UMAP, Leiden clusters, cell types.
      mod/atac: gene activity scores computed from the peak counts (dense, chunked),
                ATAC UMAP (TF-IDF + LSI on peaks), ATAC Leiden clusters.
    The top-level obs/obsm contain the cell type labels and both UMAPs.
  - A genomic-profiles (multivec) Zarr store with one pseudobulk ATAC
    accessibility track per cell type, computed from the peak counts.

Processing loosely follows
https://github.com/MicTott/spatialscape-examples/blob/main/pbmc-multiome/prepare.py
"""
import argparse

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from vitessce.data_utils import adata_to_multivec_zarr, to_dense

# Marker gene sets used to name the RNA Leiden clusters.
MARKERS = {
    "CD4 T": ["IL7R", "CD4", "CCR7", "LTB", "MAL", "TCF7"],
    "CD8 T": ["CD8A", "CD8B", "GZMK", "CCL5", "GZMH"],
    "NK": ["NKG7", "GNLY", "KLRD1", "KLRF1", "PRF1"],
    "B": ["MS4A1", "CD79A", "BANK1", "CD19"],
    "CD14 Mono": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN"],
    "CD16 Mono": ["FCGR3A", "MS4A7", "LST1", "CDKN1C"],
    "DC": ["FCER1A", "CST3", "CLEC10A", "CD1C"],
    "pDC": ["LILRA4", "IRF7", "CLEC4C", "TCF4"],
    "Plasma": ["MZB1", "JCHAIN", "IGHG1", "XBP1"],
    "Platelet": ["PPBP", "PF4", "GP9"],
}
GENOMIC_RESOLUTION = 5000
VAR_CHUNK_SIZE = 10


def tfidf_lsi(counts, n_components=50):
    """TF-IDF + truncated SVD (LSI); drops the first component, which tracks sequencing depth."""
    X = counts.tocsr().astype(np.float32, copy=True)
    X.data[:] = 1
    tf = sp.diags(1.0 / np.maximum(np.asarray(X.sum(axis=1)).ravel(), 1)) @ X
    idf = np.log1p(X.shape[0] / np.maximum(np.asarray(X.sum(axis=0)).ravel(), 1))
    tfidf = (tf @ sp.diags(idf)).tocsr()
    tfidf.data = np.log1p(tfidf.data * 1e4).astype(np.float32)
    lsi = TruncatedSVD(n_components=n_components, random_state=0).fit_transform(tfidf)[:, 1:]
    lsi /= np.linalg.norm(lsi, axis=1, keepdims=True) + 1e-9
    return lsi


def write_genomic_profiles(counts, chroms, starts, groups, output_path, assembly, obs_set_name):
    """
    Aggregate a cell-by-region count matrix into pseudobulk profiles (one per group),
    re-bin the regions to GENOMIC_RESOLUTION, normalize to counts per million,
    and write a genomic-profiles (multivec) Zarr store.
    """
    groups = pd.Categorical(groups)
    group_names = [str(g) for g in groups.categories]
    # (groups x cells) indicator matrix.
    G = sp.csr_matrix(
        (np.ones(len(groups), dtype=np.float32), (groups.codes, np.arange(len(groups)))),
        shape=(len(group_names), len(groups)),
    )
    pseudobulk = (G @ counts.tocsc().astype(np.float32)).tocsr()

    # Map each region to a fixed-size bin (by region start).
    bins_df = pd.DataFrame({"chrom": np.asarray(chroms).astype(str), "bin": np.asarray(starts).astype(np.int64) // GENOMIC_RESOLUTION})
    bin_idx, _ = pd.factorize(bins_df["chrom"] + ":" + bins_df["bin"].astype(str))
    B = sp.csr_matrix(
        (np.ones(len(bin_idx), dtype=np.float32), (np.arange(len(bin_idx)), bin_idx)),
        shape=(len(bin_idx), bin_idx.max() + 1),
    )
    binned = (pseudobulk @ B).toarray()
    first_idx = pd.Series(np.arange(len(bin_idx))).groupby(bin_idx).first().values
    new_bins = bins_df.iloc[first_idx].reset_index(drop=True)

    # Counts per million, per group.
    totals = binned.sum(axis=1, keepdims=True)
    binned = binned / np.maximum(totals, 1) * 1e6

    # Sort bins by chromosome and position, as adata_to_multivec_zarr expects contiguous chromosomes.
    order = new_bins.sort_values(["chrom", "bin"]).index.values
    new_bins = new_bins.iloc[order].reset_index(drop=True)
    binned = binned[:, order]

    start = new_bins["bin"] * GENOMIC_RESOLUTION
    var = pd.DataFrame(index=[str(i) for i in range(len(new_bins))])
    var["interval"] = (new_bins["chrom"] + ":" + start.astype(str) + "-" + (start + GENOMIC_RESOLUTION - 1).astype(str)).values
    obs = pd.DataFrame(index=group_names)
    obs["group"] = group_names
    profiles = ad.AnnData(X=binned.astype(np.float32), obs=obs, var=var)
    adata_to_multivec_zarr(
        profiles, output_path,
        obs_set_col="group", obs_set_name=obs_set_name, obs_set_vals=group_names,
        var_interval_col="interval", assembly=assembly, starting_resolution=GENOMIC_RESOLUTION,
    )


def main(args):
    sc.settings.n_jobs = 4
    a = sc.read_10x_h5(args.input_h5, gex_only=False)
    a.var_names_make_unique()
    rna = a[:, a.var["feature_types"] == "Gene Expression"].copy()
    atac = a[:, a.var["feature_types"] == "Peaks"].copy()
    print(f"Read {a.n_obs} nuclei: {rna.n_vars} genes, {atac.n_vars} peaks")

    # RNA: QC, normalization, clustering, embedding.
    rna.var["mt"] = rna.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(rna, qc_vars=["mt"], inplace=True, percent_top=None)
    sc.pp.filter_cells(rna, min_genes=500)
    rna = rna[rna.obs["pct_counts_mt"] < 20].copy()
    sc.pp.filter_genes(rna, min_cells=10)
    atac = atac[rna.obs_names].copy()
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    sc.pp.highly_variable_genes(rna, n_top_genes=2000)
    sc.pp.pca(rna, n_comps=50, mask_var="highly_variable")
    sc.pp.neighbors(rna, n_pcs=30, n_neighbors=15)
    sc.tl.leiden(rna, resolution=1.0, key_added="leiden", flavor="igraph", n_iterations=2, directed=False)
    sc.tl.umap(rna, random_state=0)

    # Name each Leiden cluster by the marker set with the highest mean score.
    score_cols = []
    for name, genes in MARKERS.items():
        present = [g for g in genes if g in rna.var_names]
        if len(present) == 0:
            print(f"Skipping marker set {name}: none of its genes passed filtering")
            continue
        col = f"score_{name}"
        sc.tl.score_genes(rna, present, score_name=col)
        score_cols.append(col)
    cluster_means = rna.obs.groupby("leiden", observed=True)[score_cols].mean()
    labels = cluster_means.idxmax(axis=1).str.replace("score_", "", regex=False)
    rna.obs["cell_type"] = rna.obs["leiden"].map(labels).astype("category")
    print(rna.obs["cell_type"].value_counts())

    # ATAC: TF-IDF + LSI, neighbors, UMAP, Leiden.
    peak_counts = atac.X.tocsr().astype(np.float32)
    atac.obsm["X_lsi"] = tfidf_lsi(peak_counts)
    sc.pp.neighbors(atac, use_rep="X_lsi", n_neighbors=20)
    sc.tl.umap(atac, random_state=0)
    sc.tl.leiden(atac, resolution=1.0, key_added="leiden", flavor="igraph", n_iterations=2, directed=False)

    # Gene activity: counts of peaks in gene promoters or within 2 kb of the gene (from Cell Ranger ARC's peak annotation).
    ann = pd.read_csv(args.input_peak_annotation, sep="\t")
    ann["peak"] = ann["chrom"] + ":" + ann["start"].astype(str) + "-" + ann["end"].astype(str)
    ann = ann.dropna(subset=["gene"])
    ann = ann.assign(gene=ann["gene"].str.split(";")).explode("gene")
    sel = ann[(ann["peak_type"] == "promoter") | (pd.to_numeric(ann["distance"], errors="coerce").abs() <= 2000)]
    sel = sel[sel["peak"].isin(atac.var_names)].drop_duplicates(["peak", "gene"])
    peak_idx = pd.Index(atac.var_names).get_indexer(sel["peak"])
    gene_cat = pd.Categorical(sel["gene"])
    link = sp.csr_matrix(
        (np.ones(len(sel), dtype=np.float32), (peak_idx, gene_cat.codes)),
        shape=(atac.n_vars, len(gene_cat.categories)),
    )
    act = ad.AnnData(X=(peak_counts @ link).tocsr(), obs=atac.obs[[]].copy(), var=pd.DataFrame(index=gene_cat.categories.astype(str)))
    sc.pp.filter_genes(act, min_cells=10)
    sc.pp.normalize_total(act, target_sum=1e4)
    sc.pp.log1p(act)
    print(f"Gene activity for {act.n_vars} genes")

    # Shared cell metadata.
    metrics = pd.read_csv(args.input_metrics, index_col="barcode").reindex(rna.obs_names)
    rna.obs["atac_fragments"] = metrics["atac_fragments"].to_numpy(dtype=float)
    rna.obs["atac_tss_fraction"] = (metrics["atac_TSS_fragments"] / metrics["atac_fragments"].clip(lower=1)).to_numpy(dtype=float)
    rna.obs["atac_frip"] = (metrics["atac_peak_region_fragments"] / metrics["atac_fragments"].clip(lower=1)).to_numpy(dtype=float)

    # Also store the ATAC clusters alongside the RNA cell metadata, so that all cell sets can be loaded from one table.
    rna.obs["leiden_atac"] = atac.obs["leiden"].values
    obs_cols = ["cell_type", "leiden", "leiden_atac", "total_counts", "n_genes_by_counts", "pct_counts_mt", "atac_fragments", "atac_tss_fraction", "atac_frip"]
    rna_out = ad.AnnData(
        X=np.asarray(to_dense(rna.X), dtype=np.float32),
        obs=rna.obs[obs_cols].copy(), var=rna.var[["highly_variable"]].copy(),
        obsm={"X_umap": rna.obsm["X_umap"], "X_pca": rna.obsm["X_pca"]},
    )
    atac.obs["cell_type"] = rna.obs["cell_type"].values
    atac.obs["leiden_rna"] = rna.obs["leiden"].values
    act.obs = atac.obs[["cell_type", "leiden", "leiden_rna"]].copy()
    act.obsm["X_umap"] = atac.obsm["X_umap"]
    act.obsm["X_lsi"] = atac.obsm["X_lsi"]
    atac_out = ad.AnnData(
        X=np.asarray(to_dense(act.X), dtype=np.float32),
        obs=act.obs[["cell_type", "leiden", "leiden_rna"]].copy(), var=act.var[[]].copy(),
        obsm={"X_umap": act.obsm["X_umap"], "X_lsi": act.obsm["X_lsi"]},
    )
    atac_out.uns["X_description"] = "Gene activity: log1p(CP10k) of ATAC peak counts in promoters or within 2 kb of each gene."

    mdata = md.MuData({"rna": rna_out, "atac": atac_out})
    mdata.obs["cell_type"] = rna.obs["cell_type"].values
    mdata.obsm["X_umap_rna"] = rna_out.obsm["X_umap"]
    mdata.obsm["X_umap_atac"] = atac_out.obsm["X_umap"]
    # Chunk the feature axis so that Vitessce can load one (or a few) features at a time.
    mdata.write_zarr(args.output_mudata, chunks=(mdata.n_obs, VAR_CHUNK_SIZE))

    # Pseudobulk ATAC profiles per cell type, from the peak counts.
    peak_coords = atac.var_names.str.extract(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$")
    write_genomic_profiles(
        peak_counts, peak_coords["chrom"].values, peak_coords["start"].astype(int).values,
        rna.obs["cell_type"].astype(str).values, args.output_profiles, assembly="hg38", obs_set_name="Cell Type",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_h5", type=str, required=True, help="Cell Ranger ARC filtered_feature_bc_matrix.h5")
    parser.add_argument("--input_peak_annotation", type=str, required=True, help="Cell Ranger ARC atac_peak_annotation.tsv")
    parser.add_argument("--input_metrics", type=str, required=True, help="Cell Ranger ARC per_barcode_metrics.csv")
    parser.add_argument("--output_mudata", type=str, required=True, help="Output MuData-Zarr store")
    parser.add_argument("--output_profiles", type=str, required=True, help="Output genomic-profiles Zarr store")
    main(parser.parse_args())
