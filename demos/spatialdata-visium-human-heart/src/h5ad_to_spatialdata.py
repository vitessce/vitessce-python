# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scanpy",
#   "scikit-misc",
#   "numpy",
#   "pandas",
#   "scipy",
#   "geopandas",
# ]
# ///
"""Convert a CELLxGENE Visium h5ad (with images in uns/spatial) to a SpatialData store.

Elements written (coordinate system "global" = full-resolution image pixels):
- images/fullres_image: the full-resolution H&E image (RGB), as a multiscale image.
- shapes/spots: the Visium spots under tissue, as circles.
- tables/table: spot-by-gene AnnData, annotating shapes/spots:
  X = log-normalized expression (as published, CSC), layers/counts = raw counts,
  var index = gene symbols, var/highly_variable = top 500 HVGs (Seurat v3, on counts).
- tables/cell_abundance: spot-by-cell-type cell2location abundance estimates
  (the obs/<cell type>_abundance columns of the CELLxGENE file), annotating shapes/spots.
"""
import argparse

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from shapely.geometry import Point
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, ShapesModel, TableModel
from spatialdata.transformations import Identity

N_TOP_GENES = 500
CS = "global"
SPOTS_KEY = "spots"
OBS_COLUMNS = ["annotation_final", "cell_type", "region", "donor_id", "age", "sex", "array_row", "array_col", "total_counts", "n_genes_by_counts"]


def process(input_path, output_path):
    adata = ad.read_h5ad(input_path)
    adata = adata[adata.obs["in_tissue"].astype(int) == 1].copy()

    [library_id] = list(adata.uns["spatial"].keys() - {"is_single"})
    library = adata.uns["spatial"][library_id]
    image = np.asarray(library["images"]["fullres"])[..., :3]  # Drop the alpha channel.
    radius = float(library["scalefactors"]["spot_diameter_fullres"]) / 2

    spot_ids = adata.obs_names.astype(str).to_numpy()
    xy = np.asarray(adata.obsm["spatial"], dtype=np.float64)  # (x, y) in full-resolution pixels.
    spots = gpd.GeoDataFrame(
        {"radius": np.full(len(spot_ids), radius)},
        geometry=[Point(x, y) for x, y in xy],
        index=pd.Index(spot_ids),
    )

    obs = adata.obs[[c for c in OBS_COLUMNS if c in adata.obs.columns]].copy()
    for col in obs.columns:
        if obs[col].dtype == object or isinstance(obs[col].dtype, pd.CategoricalDtype):
            obs[col] = obs[col].astype(str).astype("category")
    obs["region"] = pd.Categorical([SPOTS_KEY] * adata.n_obs)
    obs["spot_id"] = spot_ids

    genes = ad.AnnData(
        X=sp.csr_matrix(adata.X, dtype=np.float32),
        obs=obs,
        var=pd.DataFrame({"gene_id": adata.var_names.to_numpy()}, index=pd.Index(adata.var["feature_name"].astype(str).to_numpy())),
        layers={"counts": sp.csr_matrix(adata.raw.X, dtype=np.float32)},
        obsm={"spatial": xy.astype(np.float32)},
    )
    genes.var_names_make_unique()
    sc.pp.highly_variable_genes(genes, layer="counts", n_top_genes=N_TOP_GENES, flavor="seurat_v3")
    genes.var = genes.var[["gene_id", "highly_variable"]].copy()
    genes.uns.pop("hvg", None)
    genes.X = sp.csc_matrix(genes.X)

    abundance_cols = [c for c in adata.obs.columns if c.endswith("_abundance")]
    abundance = ad.AnnData(
        X=adata.obs[abundance_cols].to_numpy(dtype=np.float32),
        obs=obs[["region", "spot_id", "annotation_final"]].copy(),
        var=pd.DataFrame(index=pd.Index([c.removesuffix("_abundance") for c in abundance_cols])),
    )

    identity = {CS: Identity()}
    sdata = SpatialData(
        images={
            "fullres_image": Image2DModel.parse(
                np.moveaxis(image, -1, 0), dims=("c", "y", "x"), c_coords=["r", "g", "b"],
                scale_factors=[2, 2, 2, 2], chunks=(3, 1024, 1024), transformations=identity,
            ),
        },
        shapes={SPOTS_KEY: ShapesModel.parse(spots, transformations=identity)},
        tables={
            "table": TableModel.parse(genes, region=SPOTS_KEY, region_key="region", instance_key="spot_id"),
            "cell_abundance": TableModel.parse(abundance, region=SPOTS_KEY, region_key="region", instance_key="spot_id"),
        },
    )
    sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input CELLxGENE Visium .h5ad file")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    process(args.input, args.output)
