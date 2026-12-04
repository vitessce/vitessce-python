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
import gzip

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
from spatialdata.transformations import Identity, Scale

# This DBiT-seq device has 50 x 50 channels (50 um wide), and the GEO image covers the 50 x 50 pixel region.
GRID_SIZE = 50
# Fraction of each 50 um grid cell covered by a pixel (the rest is the gap between microfluidic channels).
PIXEL_FILL = 0.9

SHAPES_KEY = "pixels"


def read_matrix(path):
    # Rows are pixels named "{x}x{y}" (1-based grid positions), columns are features.
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    df.columns = df.columns.astype(str)
    return df


def make_table(df, pixel_ids, table_key):
    df = df.reindex(pixel_ids).fillna(0)
    counts = sparse.csr_matrix(df.to_numpy(dtype=np.float32))
    adata = ad.AnnData(X=counts, obs=pd.DataFrame(index=pd.Index(pixel_ids, name=None)), var=pd.DataFrame(index=df.columns))
    adata.var_names_make_unique()
    adata.layers["counts"] = counts.copy()
    adata.obs["region"] = pd.Categorical([SHAPES_KEY] * adata.n_obs)
    adata.obs["pixel_id"] = adata.obs.index.to_numpy()
    adata.obs["total_counts"] = np.asarray(counts.sum(axis=1)).ravel()
    adata.obs["n_features"] = np.diff(counts.indptr)
    return adata


def convert(rna_path, protein_path, image_path, output_path):
    rna_df = read_matrix(rna_path)
    protein_df = read_matrix(protein_path)
    pixel_ids = [p for p in rna_df.index if p in set(protein_df.index)]
    print(f"{len(pixel_ids)} pixels in both modalities ({rna_df.shape[0]} RNA, {protein_df.shape[0]} protein)")

    # RNA: log-normalized expression, with Leiden clusters and UMAP.
    rna = make_table(rna_df, pixel_ids, "rna")
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    sc.pp.highly_variable_genes(rna, n_top_genes=2000)
    rna_hvg = rna[:, rna.var["highly_variable"]].copy()
    sc.pp.scale(rna_hvg, max_value=10)
    sc.tl.pca(rna_hvg, n_comps=30)
    sc.pp.neighbors(rna_hvg, n_neighbors=15)
    sc.tl.umap(rna_hvg)
    sc.tl.leiden(rna_hvg, resolution=0.8, flavor="igraph", n_iterations=2, directed=False)
    rna.obs["leiden"] = rna_hvg.obs["leiden"].astype("category")
    rna.obsm["X_umap"] = rna_hvg.obsm["X_umap"].astype(np.float32)
    rna.X = sparse.csc_matrix(rna.X, dtype=np.float32)
    del rna.uns["log1p"]
    rna.uns.pop("hvg", None)

    # Protein (ADT): centered log-ratio (CLR) normalization across proteins within each pixel.
    protein = make_table(protein_df, pixel_ids, "protein")
    x = np.log1p(protein.layers["counts"].toarray())
    protein.X = sparse.csc_matrix((x - x.mean(axis=1, keepdims=True)).astype(np.float32))
    protein.obs["leiden"] = pd.Categorical(rna.obs["leiden"].to_numpy())

    tables = {
        "rna": TableModel.parse(rna, region=SHAPES_KEY, region_key="region", instance_key="pixel_id"),
        "protein": TableModel.parse(protein, region=SHAPES_KEY, region_key="region", instance_key="pixel_id"),
    }

    # Tissue image (the GEO PNG is grayscale stored as RGBA): keep the RGB channels.
    with gzip.open(image_path, "rb") as f:
        img = np.asarray(Image.open(f).convert("RGB"))
    img_h, img_w = img.shape[:2]
    image = Image2DModel.parse(
        np.transpose(img, (2, 0, 1)),
        dims=("c", "y", "x"),
        c_coords=["r", "g", "b"],
        transformations={"global": Identity()},
    )

    # Pixels as squares in grid units (pixel "{x}x{y}" covers [x-1, x] x [y-1, y]),
    # scaled to the image pixel space of the "global" coordinate system.
    xy = np.array([[int(v) for v in p.split("x")] for p in pixel_ids], dtype=np.float64)
    margin = (1.0 - PIXEL_FILL) / 2.0
    geoms = [box(x - 1 + margin, y - 1 + margin, x - margin, y - margin) for x, y in xy]
    pixels = gpd.GeoDataFrame(geometry=geoms, index=pd.Index(pixel_ids, name=None))
    pixels = ShapesModel.parse(pixels, transformations={
        "global": Scale([img_w / GRID_SIZE, img_h / GRID_SIZE], axes=("x", "y")),
    })

    sdata = SpatialData(images={"tissue_image": image}, shapes={SHAPES_KEY: pixels}, tables=tables)
    sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--rna', type=str, required=True, help='Input mRNA matrix (pixels x genes) .tsv.gz file')
    parser.add_argument('--protein', type=str, required=True, help='Input protein matrix (pixels x proteins) .tsv.gz file')
    parser.add_argument('--image', type=str, required=True, help='Input tissue image .png.gz file')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    convert(args.rna, args.protein, args.image, args.output)
