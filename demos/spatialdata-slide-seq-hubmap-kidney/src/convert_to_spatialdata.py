# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata>=0.12,<0.13",
#   "geopandas",
#   "numpy",
#   "pandas",
#   "scipy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
from scipy import sparse
from shapely.geometry import Point
from spatialdata import SpatialData
from spatialdata.models import ShapesModel, TableModel
from spatialdata.transformations import Scale

# Slide-seqV2 bead locations are in units of puck image pixels (0.65 um per pixel),
# and beads are 10 um in diameter.
# Reference: Stickels et al. 2021, https://doi.org/10.1038/s41587-020-0739-1
MICRONS_PER_PIXEL = 0.65
BEAD_DIAMETER_UM = 10.0

SHAPES_KEY = "beads"
TABLE_KEY = "table"


def convert(input_path, output_path):
    adata = ad.read_h5ad(input_path)

    # The HuBMAP pipeline output has a scaled (dense) X, and the log-normalized values in layers/unscaled.
    X = sparse.csc_matrix(adata.layers["unscaled"], dtype=np.float32)

    # Use gene symbols (falling back to Ensembl IDs) as the var index.
    var = adata.var[["hugo_symbol", "highly_variable"]].copy()
    var["ensembl_id"] = var.index.astype(str)
    symbols = var["hugo_symbol"].astype(object).where(var["hugo_symbol"].notna(), var["ensembl_id"])
    var.index = pd.Index(symbols.astype(str).to_numpy(), name=None)
    var["hugo_symbol"] = var["hugo_symbol"].astype(str)

    obs = adata.obs[["n_genes", "n_counts", "leiden", "predicted.ASCT.celltype", "predicted.ASCT.celltype.score"]].copy()
    obs = obs.rename(columns={
        "predicted.ASCT.celltype": "predicted_ASCT_celltype",
        "predicted.ASCT.celltype.score": "predicted_ASCT_celltype_score",
    })
    obs.index = obs.index.astype(str)
    obs["region"] = pd.Categorical([SHAPES_KEY] * obs.shape[0])
    obs["bead_id"] = obs.index.to_numpy()

    table = ad.AnnData(
        X=X,
        obs=obs,
        var=var,
        obsm={
            "X_umap": adata.obsm["X_umap"].astype(np.float32),
            "spatial": adata.obsm["X_spatial"].astype(np.float32),
        },
    )
    table.var_names_make_unique()
    table = TableModel.parse(table, region=SHAPES_KEY, region_key="region", instance_key="bead_id")

    # Beads as circles, in puck pixel units; the "global" coordinate system is in microns.
    xy = adata.obsm["X_spatial"]
    beads = gpd.GeoDataFrame(
        {"radius": np.full(xy.shape[0], BEAD_DIAMETER_UM / MICRONS_PER_PIXEL / 2.0)},
        geometry=[Point(x, y) for x, y in xy],
        index=obs.index,
    )
    beads = ShapesModel.parse(beads, transformations={"global": Scale([MICRONS_PER_PIXEL, MICRONS_PER_PIXEL], axes=("x", "y"))})

    sdata = SpatialData(shapes={SHAPES_KEY: beads}, tables={TABLE_KEY: table})
    sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, required=True, help='Input HuBMAP Slide-seq secondary_analysis.h5ad file')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    convert(args.input, args.output)
