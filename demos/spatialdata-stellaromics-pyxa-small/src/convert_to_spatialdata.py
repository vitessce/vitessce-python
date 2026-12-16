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
#   "geopandas",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
import shutil
import tempfile
from os.path import isdir

import dask
import geopandas as gpd
import numpy as np
import scanpy as sc
import shapely
from spatialdata import read_zarr
from spatialdata.models import Image2DModel, PointsModel, ShapesModel, TableModel
from spatialdata.transformations import Scale, Sequence, Translation, get_transformation
from spatialdata_io.experimental import pyxa
from vitessce.data_utils import (
    sdata_morton_sort_points,
    sdata_points_process_columns,
    sdata_points_modify_row_group_size,
)

# Keep dask's spill/shuffle files (e.g., from the `sort_values` in `sdata_morton_sort_points`)
# in the job's temp directory (TMPDIR, set by Snakemake's `tmpdir` resource).
# This overrides any `temporary-directory` in a user-level dask config (e.g., ~/.config/dask/*.yaml),
# which may point to a directory that does not exist on the machine running the job.
dask.config.set({"temporary-directory": tempfile.gettempdir()})

TABLE = "rna"
POINTS = "transcripts"
IMAGE = "mosaic_image"
SHAPES = "cell_boundaries"
SHAPES_Z = "cell_boundaries_z"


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


def subset_to_middle_z_slice(sdata):
    # Subset every element to the middle-most z-plane of the 3D DAPI mosaic, for display in 2D.
    # The elements share the z-plane grid of the mosaic (0.5 um planes), with plane k of the
    # segmentation (ZIndex) and of the transcripts (Z_pixels) in mosaic plane k + 2, so select
    # by physical z: the plane's [z_min, z_max) extent in the global coordinate system.
    image = sdata.images[IMAGE]
    full_res = image["scale0"]["image"] if "scale0" in image else image
    affine = get_transformation(full_res, to_coordinate_system="global").to_affine_matrix(
        input_axes=("z", "y", "x"), output_axes=("z", "y", "x"),
    )
    (sz, tz), (sy, ty), (sx, tx) = [(affine[i, i], affine[i, 3]) for i in range(3)]
    assert np.allclose(affine[:3, :3], np.diag([sz, sy, sx])), "Expected a scale and translation only"

    z_index = full_res.sizes["z"] // 2
    z_min, z_max = tz + z_index * sz, tz + (z_index + 1) * sz
    print(f"Middle z-plane: index {z_index} of {full_res.sizes['z']}, z in [{z_min:.3f}, {z_max:.3f}) um")

    # Image: the single z-plane, as a 2D multiscale image (downsample y/x only).
    sdata.images[IMAGE] = Image2DModel.parse(
        full_res.data[:, z_index],
        dims=("c", "y", "x"),
        c_coords=full_res.coords["c"].values,
        transformations={"global": Sequence([
            Scale([sy, sx], axes=("y", "x")),
            Translation([ty, tx], axes=("y", "x")),
        ])},
        scale_factors=[2] * 4,
        chunks=(1, 1024, 1024),
    )

    # Shapes: replace the 2D cell footprints (the union over z) with the cell polygons in this z-plane.
    shapes_z = sdata.shapes[SHAPES_Z]
    in_slice = shapes_z[(shapes_z["Z_um"] >= z_min) & (shapes_z["Z_um"] < z_max)]
    assert not in_slice["cell_id"].duplicated().any()
    # Most polygons are stored as MultiPolygons (usually of a single part), which Vitessce does not render,
    # so keep the largest part of each (on average ~99% of the area).
    polygons = [max(shapely.get_parts(geom), key=lambda part: part.area) for geom in in_slice.geometry.values]
    sdata.shapes[SHAPES] = ShapesModel.parse(
        gpd.GeoDataFrame(geometry=polygons, index=in_slice["cell_id"].values),
        transformations=get_transformation(sdata.shapes[SHAPES], get_all=True),
    )
    del sdata.shapes[SHAPES_Z]

    # Table: the cells with a polygon in this z-plane.
    # (Counts remain per whole cell, summed over z, as provided by Pyxa.)
    adata = sdata.tables[TABLE]
    adata = adata[adata.obs["cell_id"].isin(sdata.shapes[SHAPES].index)].copy()
    del adata.uns["spatialdata_attrs"]
    sdata.tables[TABLE] = TableModel.parse(adata, region=SHAPES, region_key="region", instance_key="cell_id")

    # Points: the transcripts in this z-plane, as 2D points (without the z coordinate).
    points = sdata.points[POINTS]
    transformations = get_transformation(points, get_all=True)
    df = points.compute()
    df = df[(df["z"] >= z_min) & (df["z"] < z_max)].drop(columns=["z"]).reset_index(drop=True)
    df.attrs = {}
    sdata.points[POINTS] = PointsModel.parse(
        df, coordinates={"x": "x", "y": "y"}, feature_key="Gene", instance_key="cell_id",
        transformations=transformations,
    )
    print(f"Cells: {adata.n_obs}, transcripts: {len(df)}")


def process(input_dir, output_path):
    # Shapes: cell_boundaries (2D footprint per cell, annotated by the table) and
    # cell_boundaries_z (per-cell, per-z-plane polygons, with a Z_um column).
    # Image: mosaic_image (3D, multiscale DAPI).
    # Points: transcripts (3D, x/y/z in um).
    sdata = pyxa(input_dir, labels=False)
    # Compute clusters and the UMAP using all cells, before subsetting to one z-plane.
    add_clusters(sdata.tables[TABLE])
    # Image: mosaic_image (2D). Shapes: cell_boundaries (the cell polygons in this z-plane).
    # Points: transcripts (2D). Table: rna (the cells in this z-plane).
    subset_to_middle_z_slice(sdata)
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
