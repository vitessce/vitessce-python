# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   # anndata 0.13 exposes X as a None-keyed layer, which spatialdata 0.7.3 table validation rejects.
#   "anndata==0.12.19",
#   # The experimental Pyxa (Stellaromics) reader is pending review upstream.
#   # Reference: https://github.com/scverse/spatialdata-io/pull/425
#   "spatialdata-io @ git+https://github.com/ckmah/spatialdata-io.git@7a7bb99f577d4893c9b965435903dcef7c677237",
#   "scanpy==1.12.6",
#   "leidenalg",
#   "igraph",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
import shutil
from os.path import isdir

import numpy as np
import scanpy as sc
from spatialdata import read_zarr
from spatialdata.models import Image3DModel, PointsModel
from spatialdata.transformations import get_transformation
from spatialdata_io.experimental import pyxa
from vitessce.data_utils import (
    sdata_morton_sort_points,
    sdata_points_process_columns,
    sdata_points_modify_row_group_size,
)

TABLE = "rna"
POINTS = "transcripts"
IMAGE = "mosaic_image"


def add_clusters(adata):
    # The small/ demo region does not include the Pyxa Studio export (clusters and UMAP),
    # so compute Leiden clusters and a 2D UMAP for display in Vitessce.
    # The raw counts are kept in X.
    tmp = adata.copy()
    sc.pp.filter_cells(tmp, min_counts=1)
    sc.pp.normalize_total(tmp)
    sc.pp.log1p(tmp)
    sc.pp.pca(tmp, n_comps=30)
    sc.pp.neighbors(tmp)
    sc.tl.leiden(tmp, flavor="igraph", n_iterations=2, resolution=0.5, random_state=0)
    sc.tl.umap(tmp, random_state=0)

    adata.obs["leiden"] = tmp.obs["leiden"].reindex(adata.obs_names)
    adata.obs["leiden"] = adata.obs["leiden"].cat.add_categories(["unassigned"]).fillna("unassigned")
    umap = np.full((adata.n_obs, 2), np.nan, dtype=np.float32)
    umap[adata.obs_names.get_indexer(tmp.obs_names)] = tmp.obsm["X_umap"]
    adata.obsm["X_umap"] = umap


def rebuild_image_pyramid(sdata):
    # The reader's pyramid downsamples z along with y/x (and chunks 32 z-planes together).
    # Vitessce renders one z-plane at a time from each resolution level, so every level
    # needs all of the z-planes: downsample only y/x, and chunk one z-plane at a time.
    image = sdata.images[IMAGE]
    full_res = image["scale0"]["image"] if "scale0" in image else image
    sdata.images[IMAGE] = Image3DModel.parse(
        full_res.data,
        dims=("c", "z", "y", "x"),
        c_coords=full_res.coords["c"].values,
        transformations=get_transformation(full_res, get_all=True),
        scale_factors=[{"z": 1, "y": 2, "x": 2}] * 4,
        chunks=(1, 1, 1024, 1024),
    )


def process(input_dir, output_path):
    # Shapes: cell_boundaries (2D footprint per cell, annotated by the table) and
    # cell_boundaries_z (per-cell, per-z-plane polygons, with a Z_um column).
    # Image: mosaic_image (3D, multiscale DAPI).
    # Points: transcripts (3D, x/y/z in um).
    sdata = pyxa(input_dir, labels=False)
    rebuild_image_pyramid(sdata)
    add_clusters(sdata.tables[TABLE])
    # Store X as CSC, so that Vitessce can read one gene (column) at a time.
    sdata.tables[TABLE].X = sdata.tables[TABLE].X.tocsc()

    if isdir(output_path):
        shutil.rmtree(output_path)
    sdata.write(output_path)

    # Make the points ready for tiled access.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - ../../spatialdata-xenium-rep1/src/morton_sort_points.py
    sdata = read_zarr(output_path)
    transformations = sdata[POINTS].attrs["transform"]

    sdata = sdata_morton_sort_points(sdata, POINTS)

    # Add a Gene_codes column (index into the table's var) and make the
    # dictionary-encoded columns the rightmost columns.
    ddf = sdata_points_process_columns(sdata, POINTS, var_name_col="Gene", table_name=TABLE)

    del ddf.attrs["transform"]
    sdata[f"{POINTS}_with_morton_codes"] = PointsModel.parse(
        ddf, feature_key="Gene", instance_key="cell_id", transformations=transformations
    )
    sdata.write_element(f"{POINTS}_with_morton_codes")

    sdata_points_modify_row_group_size(sdata, f"{POINTS}_with_morton_codes", row_group_size=25_000)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, required=True, help='Directory of Pyxa output files')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    process(args.input, args.output)
