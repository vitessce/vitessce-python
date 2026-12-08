# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",
#   "scanpy==1.12.6",
#   "scikit-learn==1.9.1",
#   "igraph",
#   "leidenalg",
#   "pillow",
#   "geopandas",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert one spatial ATAC-RNA-seq section (Zhang et al. 2023, Nature) to SpatialData,
plus a genomic-profiles (multivec) Zarr store of pseudobulk ATAC tracks.

Inputs:
  - RNA count matrix (genes x pixels, TSV)
  - ATAC fragments file (chrom, start, end, barcode, count; barcodes have a "-1" suffix)
  - Space Ranger-style spatial/ folder (tissue image, tissue_positions_list.csv, scalefactors_json.json)
  - GENCODE mouse (mm10) gene annotation GTF, for ATAC gene activity scores

Outputs:
  - SpatialData-Zarr store with:
      images/tissue_image: the tissue image of the section
      shapes/pixels: one circle per 20 um DBiT-seq pixel (in image pixel coordinates)
      tables/rna: log-normalized RNA expression, RNA Leiden clusters and UMAP
      tables/atac: ATAC gene activity (log-normalized Tn5 insertions in gene body + 2 kb upstream),
                   ATAC Leiden clusters (TF-IDF + LSI of 5 kb tiles) and UMAP
  - genomic-profiles (multivec) Zarr store: pseudobulk ATAC insertions per RNA cluster (mm10).
"""
import argparse
import json
from pathlib import Path

import anndata as ad
import geopandas as gpd
import negspy.coordinates as nc
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from PIL import Image
from shapely.geometry import Point
from sklearn.decomposition import TruncatedSVD
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, ShapesModel, TableModel
from spatialdata.transformations import Identity
from vitessce.data_utils import adata_to_multivec_zarr, to_dense

TILE_SIZE = 500
GENOMIC_RESOLUTION = 5000
PROMOTER_UPSTREAM = 2000
REGION = "pixels"
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"]
Image.MAX_IMAGE_PIXELS = None


def read_tiles(fragments_path, barcodes):
    """Count Tn5 insertions (both fragment ends) per barcode in fixed-size genome tiles."""
    chrom_lengths = nc.get_chrominfo("mm10").chrom_lengths
    n_tiles = np.array([chrom_lengths[c] // TILE_SIZE + 1 for c in CHROMS], dtype=np.int64)
    offsets = dict(zip(CHROMS, np.concatenate([[0], np.cumsum(n_tiles)[:-1]])))
    bc_to_i = {b: i for i, b in enumerate(barcodes)}
    mtx = sp.csr_matrix((len(barcodes), int(n_tiles.sum())), dtype=np.float32)
    reader = pd.read_csv(
        fragments_path, sep="\t", comment="#", header=None,
        names=["chrom", "start", "end", "barcode", "count"],
        dtype={"chrom": str, "start": np.int64, "end": np.int64, "barcode": str, "count": np.int32},
        chunksize=5_000_000,
    )
    for chunk in reader:
        chunk = chunk[chunk["chrom"].isin(CHROMS)]
        bc = chunk["barcode"].str.replace(r"-1$", "", regex=True).map(bc_to_i)
        keep = bc.notna().values
        chunk, bc = chunk[keep], bc[keep].astype(np.int64).values
        offset = chunk["chrom"].map(offsets).values.astype(np.int64)
        for pos in (chunk["start"].values, chunk["end"].values - 1):
            mtx = mtx + sp.csr_matrix(
                (np.ones(len(bc), dtype=np.float32), (bc, offset + pos // TILE_SIZE)),
                shape=mtx.shape,
            )
        print(f"  {int(mtx.sum())} insertions so far")
    tiles = pd.DataFrame({
        "chrom": np.repeat(CHROMS, n_tiles),
        "tile": np.concatenate([np.arange(n) for n in n_tiles]),
    })
    # Drop empty tiles.
    nonzero = np.flatnonzero(np.asarray(mtx.sum(axis=0)).ravel() > 0)
    return mtx[:, nonzero].tocsr(), tiles.iloc[nonzero].reset_index(drop=True)


def rebin(mtx, chroms, starts, resolution):
    """Sum the columns of a (rows x regions) matrix into fixed-size bins of the genome."""
    bins_df = pd.DataFrame({"chrom": np.asarray(chroms).astype(str), "bin": np.asarray(starts).astype(np.int64) // resolution})
    bin_idx, _ = pd.factorize(bins_df["chrom"] + ":" + bins_df["bin"].astype(str))
    B = sp.csr_matrix(
        (np.ones(len(bin_idx), dtype=np.float32), (np.arange(len(bin_idx)), bin_idx)),
        shape=(len(bin_idx), bin_idx.max() + 1),
    )
    first_idx = pd.Series(np.arange(len(bin_idx))).groupby(bin_idx).first().values
    return (sp.csr_matrix(mtx) @ B).tocsr(), bins_df.iloc[first_idx].reset_index(drop=True)


def tfidf_lsi(counts, n_components=30):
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


def gene_activity(tile_mtx, tiles, gtf_path):
    """Sum Tn5 insertions in the tiles overlapping each protein-coding gene body plus 2 kb upstream."""
    gtf = pd.read_csv(
        gtf_path, sep="\t", comment="#", header=None,
        names=["chrom", "source", "feature", "start", "end", "score", "strand", "frame", "attrs"],
    )
    genes = gtf[gtf["feature"] == "gene"].copy()
    genes["gene_name"] = genes["attrs"].str.extract(r'gene_name "([^"]+)"', expand=False)
    genes["gene_type"] = genes["attrs"].str.extract(r'gene_type "([^"]+)"', expand=False)
    genes = genes[(genes["gene_type"] == "protein_coding") & genes["chrom"].isin(CHROMS)]
    genes = genes.drop_duplicates("gene_name")
    start = np.where(genes["strand"] == "+", genes["start"] - PROMOTER_UPSTREAM, genes["start"])
    end = np.where(genes["strand"] == "+", genes["end"], genes["end"] + PROMOTER_UPSTREAM)
    genes["t0"] = np.maximum(start, 0) // TILE_SIZE
    genes["t1"] = end // TILE_SIZE

    tile_index = pd.Series(np.arange(len(tiles)), index=tiles["chrom"] + ":" + tiles["tile"].astype(str))
    gene_i = np.repeat(np.arange(len(genes)), (genes["t1"] - genes["t0"] + 1).values)
    tile_t = np.concatenate([np.arange(a, b + 1) for a, b in zip(genes["t0"].values, genes["t1"].values)])
    tile_chrom = np.repeat(genes["chrom"].values, (genes["t1"] - genes["t0"] + 1).values)
    tile_j = tile_index.reindex(pd.Series(tile_chrom) + ":" + pd.Series(tile_t).astype(str)).values
    keep = ~np.isnan(tile_j)
    link = sp.csr_matrix(
        (np.ones(keep.sum(), dtype=np.float32), (tile_j[keep].astype(np.int64), gene_i[keep])),
        shape=(len(tiles), len(genes)),
    )
    return (tile_mtx @ link).tocsr(), genes["gene_name"].values


def write_genomic_profiles(tile_mtx, tiles, groups, output_path, obs_set_name):
    """Pseudobulk the tile counts per group, re-bin to GENOMIC_RESOLUTION, normalize to CPM, write multivec Zarr."""
    groups = pd.Categorical(groups)
    group_names = [str(g) for g in groups.categories]
    G = sp.csr_matrix(
        (np.ones(len(groups), dtype=np.float32), (groups.codes, np.arange(len(groups)))),
        shape=(len(group_names), len(groups)),
    )
    binned, bins = rebin(G @ tile_mtx, tiles["chrom"].values, tiles["tile"].values * TILE_SIZE, GENOMIC_RESOLUTION)
    binned = binned.toarray()
    binned = binned / np.maximum(binned.sum(axis=1, keepdims=True), 1) * 1e6
    order = bins.sort_values(["chrom", "bin"]).index.values
    bins, binned = bins.iloc[order].reset_index(drop=True), binned[:, order]
    start = bins["bin"] * GENOMIC_RESOLUTION
    var = pd.DataFrame(index=[str(i) for i in range(len(bins))])
    var["interval"] = (bins["chrom"] + ":" + start.astype(str) + "-" + (start + GENOMIC_RESOLUTION - 1).astype(str)).values
    obs = pd.DataFrame({"group": group_names}, index=group_names)
    adata_to_multivec_zarr(
        ad.AnnData(X=binned.astype(np.float32), obs=obs, var=var), output_path,
        obs_set_col="group", obs_set_name=obs_set_name, obs_set_vals=group_names,
        var_interval_col="interval", assembly="mm10", starting_resolution=GENOMIC_RESOLUTION,
    )


def cluster(adata, use_rep, key, resolution=0.8):
    sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=15)
    sc.tl.leiden(adata, resolution=resolution, key_added=key, flavor="igraph", n_iterations=2, directed=False)
    sc.tl.umap(adata, random_state=0)
    adata.obs[key] = pd.Categorical(["Cluster " + str(c) for c in adata.obs[key]])


def make_table(adata, obs_cols, obsm_keys):
    adata = ad.AnnData(
        X=np.asarray(to_dense(adata.X), dtype=np.float32),
        obs=adata.obs[obs_cols].copy(),
        var=adata.var[[]].copy(),
        obsm={key: np.asarray(adata.obsm[key], dtype=np.float32) for key in obsm_keys},
    )
    adata.obs["region"] = pd.Categorical([REGION] * adata.n_obs)
    adata.obs["barcode"] = adata.obs_names.values
    return TableModel.parse(adata, region=REGION, region_key="region", instance_key="barcode")


def main(args):
    spatial_dir = Path(args.spatial_dir)

    # RNA (genes x pixels) -> pixels x genes.
    counts = pd.read_csv(args.rna, sep="\t", index_col=0)
    rna = ad.AnnData(
        X=sp.csr_matrix(counts.to_numpy().T.astype(np.float32)),
        obs=pd.DataFrame(index=counts.columns.astype(str)),
        var=pd.DataFrame(index=counts.index.astype(str)),
    )
    rna.var_names_make_unique()

    # Pixel positions (Space Ranger-style; all pixels are "in tissue").
    pos = pd.read_csv(
        spatial_dir / "tissue_positions_list.csv", header=None, index_col=0,
        names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"],
    )
    pos.index = pos.index.astype(str)
    rna = rna[rna.obs_names.isin(pos.index)].copy()
    pos = pos.loc[rna.obs_names]
    xy = pos[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=np.float64)
    with open(spatial_dir / "scalefactors_json.json") as f:
        scalefactors = json.load(f)
    radius = scalefactors["spot_diameter_fullres"] / 2.0
    print(f"RNA: {rna.n_obs} pixels x {rna.n_vars} genes")

    sc.pp.calculate_qc_metrics(rna, inplace=True, percent_top=None)
    sc.pp.filter_genes(rna, min_cells=10)
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    sc.pp.highly_variable_genes(rna, n_top_genes=2000)
    sc.pp.pca(rna, n_comps=30, mask_var="highly_variable")
    cluster(rna, "X_pca", "rna_cluster")
    rna.obsm["spatial"] = xy

    # ATAC: 500 bp tiles -> 5 kb tiles for LSI/clustering, and gene activity.
    tile_mtx, tiles = read_tiles(args.fragments, list(rna.obs_names))
    print(f"ATAC: {tile_mtx.shape[1]} tiles, {int(tile_mtx.sum())} insertions")
    tiles5k, _ = rebin(tile_mtx, tiles["chrom"].values, tiles["tile"].values * TILE_SIZE, GENOMIC_RESOLUTION)
    n_pix = np.asarray((tiles5k > 0).sum(axis=0)).ravel()
    tiles5k = tiles5k[:, n_pix >= 10]
    act, gene_names = gene_activity(tile_mtx, tiles, args.gtf)
    atac = ad.AnnData(X=act, obs=pd.DataFrame(index=rna.obs_names.copy()), var=pd.DataFrame(index=gene_names))
    atac.obs["atac_insertions"] = np.asarray(tile_mtx.sum(axis=1)).ravel()
    atac.obsm["X_lsi"] = tfidf_lsi(tiles5k)
    cluster(atac, "X_lsi", "atac_cluster")
    sc.pp.filter_genes(atac, min_cells=10)
    sc.pp.normalize_total(atac, target_sum=1e4)
    sc.pp.log1p(atac)
    atac.obsm["spatial"] = xy
    atac.obs["rna_cluster"] = rna.obs["rna_cluster"].values
    rna.obs["atac_cluster"] = atac.obs["atac_cluster"].values
    rna.obs["atac_insertions"] = atac.obs["atac_insertions"].values
    print(f"ATAC gene activity: {atac.n_vars} genes")

    # Tissue image (RGBA PNG -> RGB, channels first), in the same (full-resolution) pixel coordinates.
    img = np.asarray(Image.open(spatial_dir / "tissue_hires_image.png").convert("RGB"))
    img = np.transpose(img, (2, 0, 1))
    image = Image2DModel.parse(
        img, dims=("c", "y", "x"), c_coords=["r", "g", "b"],
        scale_factors=[2, 2], chunks=(3, 512, 512),
        transformations={"global": Identity()},
    )

    pixels = gpd.GeoDataFrame(
        {"radius": np.full(rna.n_obs, radius)},
        geometry=[Point(x, y) for x, y in xy],
        index=rna.obs_names.copy(),
    )
    shapes = ShapesModel.parse(pixels, transformations={"global": Identity()})

    sdata = SpatialData(
        images={"tissue_image": image},
        shapes={REGION: shapes},
        tables={
            "rna": make_table(rna, ["rna_cluster", "atac_cluster", "total_counts", "n_genes_by_counts", "atac_insertions"], ["X_umap", "X_pca", "spatial"]),
            "atac": make_table(atac, ["atac_cluster", "rna_cluster", "atac_insertions"], ["X_umap", "X_lsi", "spatial"]),
        },
    )
    sdata.write(args.output_sdata, overwrite=True)

    write_genomic_profiles(tile_mtx, tiles, rna.obs["rna_cluster"].astype(str).values, args.output_profiles, obs_set_name="RNA Cluster")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rna", type=str, required=True, help="RNA count matrix TSV (genes x pixels)")
    parser.add_argument("--fragments", type=str, required=True, help="ATAC fragments .tsv.gz")
    parser.add_argument("--spatial_dir", type=str, required=True, help="Space Ranger-style spatial/ folder")
    parser.add_argument("--gtf", type=str, required=True, help="GENCODE mouse gene annotation GTF (mm10)")
    parser.add_argument("--output_sdata", type=str, required=True, help="Output SpatialData-Zarr store")
    parser.add_argument("--output_profiles", type=str, required=True, help="Output genomic-profiles Zarr store")
    main(parser.parse_args())
