# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata==0.13.4",
#   "mudata==0.4.1",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert a HuBMAP SNARE-seq2 [Salmon + ArchR + Muon] secondary analysis MuData
(.h5mu) into Vitessce-friendly outputs.

The HuBMAP secondary_analysis.h5mu has three modalities:
  - rna: Salmon gene expression (scaled X; log-normalized values in raw.X),
         Azimuth/CellTypist-style cell type predictions (obs/predicted_label), UMAP.
  - atac_cbg: ArchR cell-by-gene (gene score) matrix, with its own UMAP and Leiden clusters.
  - atac_cbb: ArchR cell-by-bin (500 bp tiles) binarized accessibility matrix.
  plus a joint (MOFA + WNN) UMAP and Leiden clusters at the top level.

Outputs:
  - A MuData-Zarr store with modalities (sharing the same obs index/order):
      mod/rna:  log-normalized gene expression (dense, chunked), RNA UMAP, cell type labels.
      mod/atac: log1p ArchR gene scores (dense, chunked), ATAC UMAP, ATAC clusters.
    and a top-level obs (cell types, joint Leiden clusters) and obsm (joint UMAP).
  - A genomic-profiles (multivec) Zarr store with one pseudobulk ATAC track per
    predicted cell type, aggregated from the 500 bp tile matrix.
"""
import argparse

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp
from vitessce.data_utils import adata_to_multivec_zarr, to_dense

GENOMIC_RESOLUTION = 5000
VAR_CHUNK_SIZE = 10
MIN_CELLS = 3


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
    pseudobulk = (G @ sp.csr_matrix(counts, dtype=np.float32)).tocsr()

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
    mdata = md.read_h5mu(args.input)
    print(mdata)
    rna = mdata["rna"]
    cbg = mdata["atac_cbg"]
    cbb = mdata["atac_cbb"]

    # Use one shared obs order (that of the top-level MuData object) for every modality.
    obs_names = mdata.obs_names
    for mod in (rna, cbg, cbb):
        obs_names = obs_names.intersection(mod.obs_names, sort=False)
    print(f"{len(obs_names)} nuclei shared across modalities")

    # RNA: log-normalized expression is stored in raw.X (X is scaled/clipped).
    rna_raw = rna.raw.to_adata()[obs_names].copy()
    rna_obs = rna.obs.loc[obs_names]
    rna_raw.obs = rna_obs[["predicted_label", "predicted_CLID", "prediction_score", "azimuth_label", "leiden"]].copy()
    rna_raw.obs = rna_raw.obs.rename(columns={"predicted_label": "cell_type", "leiden": "leiden_rna"})
    # Also store the ATAC and joint (WNN) clusters alongside the RNA cell metadata,
    # so that all cell sets can be loaded from one table.
    rna_raw.obs["leiden_atac"] = cbg.obs.loc[obs_names, "leiden"].values
    rna_raw.obs["leiden_wnn"] = mdata.obs.loc[obs_names, "leiden_wnn"].values
    rna_raw.obsm["X_umap"] = rna[obs_names].obsm["X_umap"]
    n_cells = np.asarray((rna_raw.X > 0).sum(axis=0)).ravel()
    rna_raw = rna_raw[:, n_cells >= MIN_CELLS].copy()
    # Use gene symbols as feature labels where available.
    rna_raw.var["hugo_symbol"] = rna_raw.var["hugo_symbol"].astype(str).where(rna_raw.var["hugo_symbol"].notna(), rna_raw.var_names.to_series())
    rna_out = ad.AnnData(
        X=np.asarray(to_dense(rna_raw.X), dtype=np.float32),
        obs=rna_raw.obs[["cell_type", "predicted_CLID", "prediction_score", "azimuth_label", "leiden_rna", "leiden_atac", "leiden_wnn"]].copy(),
        var=rna_raw.var[["hugo_symbol", "highly_variable"]].copy(),
        obsm={"X_umap": np.asarray(rna_raw.obsm["X_umap"], dtype=np.float32)},
    )
    print(f"RNA: {rna_out.shape}")

    # ATAC: ArchR gene scores (cell x gene), log1p-transformed.
    atac = cbg[obs_names].copy()
    atac.X = sp.csr_matrix(atac.X)
    n_cells = np.asarray((atac.X > 0).sum(axis=0)).ravel()
    atac = atac[:, n_cells >= MIN_CELLS].copy()
    atac.X = atac.X.log1p()
    atac.obs = atac.obs.rename(columns={"leiden": "leiden_atac", "Clusters": "archr_clusters"})
    atac.obs["cell_type"] = rna_out.obs["cell_type"].values
    atac_out = ad.AnnData(
        X=np.asarray(to_dense(atac.X), dtype=np.float32),
        obs=atac.obs[["cell_type", "leiden_atac", "archr_clusters", "TSSEnrichment", "nFrags"]].copy(),
        var=atac.var[["highly_variable"]].copy(),
        obsm={"X_umap": np.asarray(atac.obsm["X_umap"], dtype=np.float32)},
    )
    atac_out.uns["X_description"] = "log1p of ArchR gene scores."
    print(f"ATAC gene scores: {atac_out.shape}")

    out = md.MuData({"rna": rna_out, "atac": atac_out})
    out.obs["cell_type"] = rna_out.obs["cell_type"].values
    out.obs["leiden_wnn"] = mdata.obs.loc[obs_names, "leiden_wnn"].values
    out.obsm["X_umap"] = np.asarray(mdata[obs_names].obsm["X_umap"], dtype=np.float32)
    out.uns["hubmap_id"] = args.hubmap_id
    # Chunk the feature axis so that Vitessce can load one (or a few) features at a time.
    out.write_zarr(args.output_mudata, chunks=(out.n_obs, VAR_CHUNK_SIZE))

    # Pseudobulk ATAC profiles per predicted cell type, from the 500 bp tile matrix.
    tiles = cbb[obs_names]
    chroms = "chr" + tiles.var["chrom"].astype(str).str.replace("^chr", "", regex=True)
    starts = tiles.var["bin_start"].astype(str).astype(float).astype(np.int64)
    write_genomic_profiles(
        tiles.X, chroms.values, starts.values, rna_out.obs["cell_type"].astype(str).values,
        args.output_profiles, assembly="hg38", obs_set_name="Cell Type",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="HuBMAP secondary_analysis.h5mu")
    parser.add_argument("--hubmap_id", type=str, required=True, help="HuBMAP ID of the dataset, stored in uns")
    parser.add_argument("--output_mudata", type=str, required=True, help="Output MuData-Zarr store")
    parser.add_argument("--output_profiles", type=str, required=True, help="Output genomic-profiles Zarr store")
    main(parser.parse_args())
