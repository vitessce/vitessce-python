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
#   "geopandas",
#   "pillow",
# ]
# ///
"""Convert the GEO Space Ranger outputs of one Visium sample to a SpatialData store.

Inputs (GEO supplementary files of one sample, prefixed by <prefix>_):
matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz (filtered feature-barcode matrix),
tissue_positions_list.csv.gz (Space Ranger 1.x format, without a header),
scalefactors_json.json.gz, and tissue_hires_image.png.gz.

Elements written (coordinate system "global" = full-resolution image pixels):
- images/hires_image: the high-resolution H&E image, scaled to full-resolution pixels.
- shapes/spots: the spots in the filtered matrix, as circles.
- tables/table: spot-by-gene AnnData annotating shapes/spots, with X = log-normalized
  expression (CSC), layers/counts = raw counts, var/highly_variable (top 500 HVGs),
  Leiden clusters (obs/leiden), and a UMAP (obsm/X_umap).
"""
import argparse
import gzip
import json
from os.path import join

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from PIL import Image
from scipy.io import mmread
from shapely.geometry import Point
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, ShapesModel, TableModel
from spatialdata.transformations import Identity, Scale

N_TOP_GENES = 500
CS = "global"
SPOTS_KEY = "spots"
POSITION_COLUMNS = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]


def read_counts(raw_dir, prefix):
    counts = sp.csr_matrix(mmread(join(raw_dir, f"{prefix}_matrix.mtx.gz")).T, dtype=np.float32)
    barcodes = pd.read_csv(join(raw_dir, f"{prefix}_barcodes.tsv.gz"), header=None, sep="\t")[0].astype(str)
    features = pd.read_csv(join(raw_dir, f"{prefix}_features.tsv.gz"), header=None, sep="\t")
    var = pd.DataFrame({"gene_id": features[0].astype(str).to_numpy(), "feature_type": features[2].astype(str).to_numpy()}, index=pd.Index(features[1].astype(str).to_numpy()))
    adata = ad.AnnData(X=counts, obs=pd.DataFrame(index=pd.Index(barcodes.to_numpy())), var=var)
    adata.var_names_make_unique()
    return adata[:, adata.var["feature_type"] == "Gene Expression"].copy()


def process(raw_dir, prefix, output_path):
    adata = read_counts(raw_dir, prefix)

    positions = pd.read_csv(join(raw_dir, f"{prefix}_tissue_positions_list.csv.gz"), header=None, names=POSITION_COLUMNS)
    positions = positions.set_index("barcode").loc[adata.obs_names]
    with gzip.open(join(raw_dir, f"{prefix}_scalefactors_json.json.gz"), "rt") as f:
        scalefactors = json.load(f)
    with gzip.open(join(raw_dir, f"{prefix}_tissue_hires_image.png.gz"), "rb") as f:
        hires = np.asarray(Image.open(f).convert("RGB"))

    spot_ids = adata.obs_names.astype(str).to_numpy()
    xy = positions[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=np.float64)
    radius = float(scalefactors["spot_diameter_fullres"]) / 2
    spots = gpd.GeoDataFrame(
        {"radius": np.full(len(spot_ids), radius)},
        geometry=[Point(x, y) for x, y in xy],
        index=pd.Index(spot_ids),
    )

    adata.obs["in_tissue"] = positions["in_tissue"].to_numpy()
    adata.obs["array_row"] = positions["array_row"].to_numpy()
    adata.obs["array_col"] = positions["array_col"].to_numpy()
    adata.obs["region"] = pd.Categorical([SPOTS_KEY] * adata.n_obs)
    adata.obs["spot_id"] = spot_ids
    adata.obsm["spatial"] = xy.astype(np.float32)

    # Normalization, HVGs, and Leiden clusters (for cell sets) and a UMAP.
    adata.layers["counts"] = adata.X.copy()
    sc.pp.calculate_qc_metrics(adata, inplace=True, percent_top=None, log1p=False)
    sc.pp.highly_variable_genes(adata, layer="counts", n_top_genes=N_TOP_GENES, flavor="seurat_v3")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30, mask_var="highly_variable")
    sc.pp.neighbors(adata)
    sc.tl.umap(adata, random_state=0)
    sc.tl.leiden(adata, resolution=0.8, flavor="igraph", n_iterations=2, random_state=0)
    adata.obs["leiden"] = pd.Categorical(
        [f"Cluster {c}" for c in adata.obs["leiden"]],
        categories=[f"Cluster {c}" for c in sorted(adata.obs["leiden"].unique(), key=int)],
    )
    adata.obsm["X_umap"] = adata.obsm["X_umap"].astype(np.float32)
    for key in ["X_pca"]:
        adata.obsm.pop(key, None)
    adata.varm.pop("PCs", None)
    adata.obsp.clear()
    for key in ["hvg", "log1p", "pca", "neighbors", "umap", "leiden"]:
        adata.uns.pop(key, None)
    adata.var = adata.var[["gene_id", "highly_variable"]].copy()
    adata.X = sp.csc_matrix(adata.X, dtype=np.float32)

    identity = {CS: Identity()}
    hires_scale = 1 / float(scalefactors["tissue_hires_scalef"])
    sdata = SpatialData(
        images={
            "hires_image": Image2DModel.parse(
                np.moveaxis(hires, -1, 0), dims=("c", "y", "x"), c_coords=["r", "g", "b"],
                scale_factors=[2, 2], chunks=(3, 1024, 1024),
                transformations={CS: Scale([hires_scale, hires_scale], axes=("y", "x"))},
            ),
        },
        shapes={SPOTS_KEY: ShapesModel.parse(spots, transformations=identity)},
        tables={"table": TableModel.parse(adata, region=SPOTS_KEY, region_key="region", instance_key="spot_id")},
    )
    sdata.write(output_path, overwrite=True)
    print(sdata)
    print(sdata.tables["table"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input_dir", type=str, required=True, help="Directory with the GEO supplementary files")
    parser.add_argument("-p", "--prefix", type=str, required=True, help="File name prefix, e.g., GSM9080376_148071")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input_dir, args.prefix, args.output)
