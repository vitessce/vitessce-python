# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata>=0.12,<0.13",
#   "scanpy[leiden]==1.12.6",
#   "geopandas",
#   "numpy",
#   "pandas",
#   "pillow",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
import json
from os.path import join

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import scanpy as sc
from PIL import Image
from scipy import sparse
from shapely.geometry import box
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, ShapesModel, TableModel
from spatialdata.transformations import Identity

# Fraction of each grid cell covered by a pixel (the rest is the gap between microfluidic channels).
PIXEL_FILL = 0.9

SHAPES_KEY = "pixels"

# The tissue image is large and has no full-resolution scale factor besides 1,
# so Image() would refuse it without this.
Image.MAX_IMAGE_PIXELS = None


def read_positions(spatial_dir):
    # Space Ranger v1 style tissue_positions_list.csv (no header).
    pos = pd.read_csv(
        join(spatial_dir, "tissue_positions_list.csv"),
        header=None,
        names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
        index_col=0,
    )
    pos.index = pos.index.astype(str)
    return pos[pos["in_tissue"] == 1]


def to_table(adata, pixel_ids):
    adata = adata[pixel_ids].copy()
    adata.obs["region"] = pd.Categorical([SHAPES_KEY] * adata.n_obs)
    adata.obs["pixel_id"] = adata.obs.index.to_numpy()
    adata.X = sparse.csc_matrix(adata.X, dtype=np.float32)
    return TableModel.parse(adata, region=SHAPES_KEY, region_key="region", instance_key="pixel_id")


def convert(rna_path, spatial_dir, gene_scores_path, output_path):
    pos = read_positions(spatial_dir)
    with open(join(spatial_dir, "scalefactors_json.json")) as f:
        spot_diameter = json.load(f)["spot_diameter_fullres"]

    # RNA: genes x pixels TSV.
    counts = pd.read_csv(rna_path, sep="\t", index_col=0)
    rna = ad.AnnData(
        X=sparse.csr_matrix(counts.to_numpy(dtype=np.float32).T),
        obs=pd.DataFrame(index=pd.Index(counts.columns.astype(str), name=None)),
        var=pd.DataFrame(index=pd.Index(counts.index.astype(str), name=None)),
    )
    rna.var_names_make_unique()

    # CUT&Tag gene scores (from fragments_to_gene_scores.py).
    cut = ad.read_h5ad(gene_scores_path)
    cut.obs.index = cut.obs.index.astype(str)
    cut.var.index.name = None

    pixel_ids = [p for p in pos.index if p in set(rna.obs_names) and p in set(cut.obs_names)]
    print(f"{len(pixel_ids)} in-tissue pixels in both modalities ({rna.n_obs} RNA, {cut.n_obs} CUT&Tag, {pos.shape[0]} in tissue)")
    rna = rna[pixel_ids].copy()
    cut = cut[pixel_ids].copy()

    # RNA: QC metrics, log-normalization, Leiden clusters, and UMAP.
    rna.layers["counts"] = rna.X.copy()
    rna.obs["total_counts"] = np.asarray(rna.X.sum(axis=1)).ravel()
    rna.obs["n_genes"] = np.diff(rna.X.indptr)
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    sc.pp.highly_variable_genes(rna, n_top_genes=2000)
    hvg = rna[:, rna.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, n_comps=30)
    sc.pp.neighbors(hvg, n_neighbors=15)
    sc.tl.umap(hvg)
    sc.tl.leiden(hvg, resolution=0.8, flavor="igraph", n_iterations=2, directed=False)
    rna.obs["rna_leiden"] = hvg.obs["leiden"].astype("category")
    rna.obsm["X_umap_rna"] = hvg.obsm["X_umap"].astype(np.float32)
    rna.uns.pop("log1p", None)
    rna.uns.pop("hvg", None)

    # CUT&Tag: log-normalized gene scores; clusters and UMAP from the tile matrix.
    cut.layers["counts"] = sparse.csr_matrix(cut.X, dtype=np.float32)
    cut.X = sparse.csr_matrix(cut.X, dtype=np.float32)
    sc.pp.normalize_total(cut, target_sum=1e4)
    sc.pp.log1p(cut)
    cut.uns.pop("log1p", None)
    cut.obs["cut_and_tag_leiden"] = pd.Categorical(cut.obs.pop("leiden").astype(str))
    cut.obsm["X_umap_cut_and_tag"] = cut.obsm.pop("X_umap").astype(np.float32)

    # Copy the cross-modality annotations to both tables, so that either can be used for obsSets/embeddings.
    rna.obs["cut_and_tag_leiden"] = pd.Categorical(cut.obs["cut_and_tag_leiden"].to_numpy())
    rna.obsm["X_umap_cut_and_tag"] = cut.obsm["X_umap_cut_and_tag"]
    cut.obs["rna_leiden"] = pd.Categorical(rna.obs["rna_leiden"].to_numpy())
    cut.obsm["X_umap_rna"] = rna.obsm["X_umap_rna"]

    tables = {
        "rna": to_table(rna, pixel_ids),
        "cut_and_tag": to_table(cut, pixel_ids),
    }

    # Tissue image (RGBA PNG): keep the RGB channels.
    img = np.asarray(Image.open(join(spatial_dir, "tissue_hires_image.png")).convert("RGB"))
    image = Image2DModel.parse(
        np.transpose(img, (2, 0, 1)),
        dims=("c", "y", "x"),
        c_coords=["r", "g", "b"],
        scale_factors=[2, 2, 2],
        chunks=(3, 1024, 1024),
        transformations={"global": Identity()},
    )

    # Pixels as squares centered on the spot positions, in image pixel units
    # (scalefactors_json.json has tissue_hires_scalef = 1).
    p = pos.loc[pixel_ids]
    half = spot_diameter * PIXEL_FILL / 2.0
    geoms = [box(x - half, y - half, x + half, y + half) for x, y in zip(p["pxl_col"], p["pxl_row"])]
    pixels = gpd.GeoDataFrame(geometry=geoms, index=pd.Index(pixel_ids, name=None))
    pixels = ShapesModel.parse(pixels, transformations={"global": Identity()})

    sdata = SpatialData(images={"tissue_image": image}, shapes={SHAPES_KEY: pixels}, tables=tables)
    sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--rna', type=str, required=True, help='Input RNA matrix (genes x pixels) .tsv.gz file')
    parser.add_argument('--spatial', type=str, required=True, help='Input Space Ranger-style spatial/ directory')
    parser.add_argument('--gene_scores', type=str, required=True, help='Input CUT&Tag gene score .h5ad file')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    convert(args.rna, args.spatial, args.gene_scores, args.output)
