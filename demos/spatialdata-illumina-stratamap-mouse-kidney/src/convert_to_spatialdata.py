# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scikit-learn",
#   "igraph",
#   "shapely",
#   "geopandas",
#   "tifffile",
#   "imagecodecs",
#   "ome-types",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert one sample of the DRAGEN StrataMap (Illumina StrataMap Spatial Transcriptome) results
folder into a SpatialData store.

Expected inputs (per the DRAGEN StrataMap output documentation,
https://help.bioinsight.illumina.com/dragen-stratamap/dragen-stratamap/outputs/results-folder):
  <results_dir>/<SAMPLE_ID>_cell_binned/{matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz}
      matrix is genes x cells; barcodes are "cell<ID>:<Y>:<X>" (cell centroid, global substrate um)
  <results_dir>/<SAMPLE_ID>_Expanded_5um_cell_contour_coords.csv
      columns cell_id, vertex_x, vertex_y (global substrate um)
  <results_dir>/<SAMPLE_ID>.ome.tiff (or *_registered.ome.tiff)
      pages: original-resolution H&E (RGB), 1 um/pixel H&E (RGB), tissue mask (1 um/pixel);
      local sample coordinates, with the sample's global offset (Global_left, Global_top, in um)
      in the OME metadata.

Elements written:
- images/he: the 1 um/pixel registered H&E image (multiscale, RGB).
- shapes/cell_boundaries: cell polygons (nuclei expanded by 5 um).
- tables/table: cell-by-gene AnnData (X = log-normalized, layers/counts = raw counts) with Leiden clusters.

Coordinate system ("global"): the sample's local frame in um (= pixels of the 1 um/pixel H&E).
Global substrate coordinates are converted by subtracting (Global_left, Global_top).
"""
import argparse
import glob
import json
import re
from os.path import join, isdir, basename

import numpy as np
import pandas as pd
import geopandas as gpd
import igraph as ig
import scipy.io
import scipy.sparse as sp
import tifffile
from anndata import AnnData
from shapely.geometry import Polygon
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, ShapesModel, TableModel
from spatialdata.transformations import Identity

CS = "global"


def find_one(patterns, what):
    for pattern in patterns:
        matches = sorted(glob.glob(pattern))
        if matches:
            return matches[0]
    raise FileNotFoundError(f"Could not find the {what}; tried {patterns}")


def read_global_offset(ome_xml):
    """Return (global_left, global_top) in um from the OME-XML, or None."""
    from ome_types import from_xml
    ome = from_xml(ome_xml)
    # Method 1: map annotation with GlobalPos_left / GlobalPos_top.
    if ome.structured_annotations is not None:
        obj = json.loads(ome.structured_annotations.model_dump_json()) if hasattr(ome.structured_annotations, "model_dump_json") else {}
        for ann in obj.get("map_annotations", []):
            value = ann.get("value")
            if isinstance(value, dict) and "GlobalPos_left" in value and "GlobalPos_top" in value:
                return float(value["GlobalPos_left"]), float(value["GlobalPos_top"])
            if isinstance(value, dict) and "ms" in value:  # list of {k, value} pairs
                kv = {m.get("k"): m.get("value") for m in value["ms"]}
                if "GlobalPos_left" in kv and "GlobalPos_top" in kv:
                    return float(kv["GlobalPos_left"]), float(kv["GlobalPos_top"])
    # Method 2: plane position.
    for image in ome.images:
        if image.pixels and image.pixels.planes:
            plane = image.pixels.planes[0]
            if plane.position_x is not None and plane.position_y is not None:
                return float(plane.position_x), float(plane.position_y)
    # Method 3: regex fallback on the raw XML.
    left = re.search(r'GlobalPos_left[^0-9\-]*?(-?[0-9.]+)', ome_xml)
    top = re.search(r'GlobalPos_top[^0-9\-]*?(-?[0-9.]+)', ome_xml)
    if left and top:
        return float(left.group(1)), float(top.group(1))
    return None


def load_he_image(ome_tiff_path):
    """Return the 1 um/pixel H&E image as (c, y, x) uint8, plus the global offset."""
    with tifffile.TiffFile(ome_tiff_path) as tif:
        # The docs list the planes in different orders on different pages, so pick
        # the smallest RGB page: the original-resolution H&E is finer than 1 um/pixel.
        rgb_pages = [p for p in tif.pages if p.samplesperpixel >= 3]
        if not rgb_pages:
            raise ValueError("No RGB page found in the OME-TIFF.")
        page = min(rgb_pages, key=lambda p: p.shape[0] * p.shape[1])
        image = page.asarray()[..., :3]
        offset = read_global_offset(tif.ome_metadata) if tif.ome_metadata else None
    if image.dtype != np.uint8:
        image = (255 * (image.astype(np.float32) / max(1, image.max()))).astype(np.uint8)
    return np.moveaxis(image, -1, 0), offset


def load_cell_binned(mtx_dir):
    X = sp.csr_matrix(scipy.io.mmread(join(mtx_dir, "matrix.mtx.gz")).T, dtype=np.float32)  # cells x genes
    barcodes = pd.read_csv(join(mtx_dir, "barcodes.tsv.gz"), sep="\t", header=None)[0].astype(str)
    features = pd.read_csv(join(mtx_dir, "features.tsv.gz"), sep="\t", header=None)
    parts = barcodes.str.split(":", expand=True)
    cell_ids = parts[0].str.replace(r"^cell", "", regex=True)
    gene_names = features[1] if features.shape[1] > 1 else features[0]
    var = pd.DataFrame(index=pd.Index(gene_names.astype(str).to_numpy(), name=None))
    var["gene_ids"] = features[0].astype(str).to_numpy()
    if features.shape[1] > 2:
        var["feature_types"] = features[2].astype(str).to_numpy()
    adata = AnnData(X=X, obs=pd.DataFrame(index=pd.Index(cell_ids.to_numpy())), var=var)
    adata.var_names_make_unique()
    adata.obs["barcode"] = barcodes.to_numpy()
    # Barcode format: cell<ID>:<Y>:<X> (global um).
    adata.obsm["spatial"] = np.stack([parts[2].astype(float).to_numpy(), parts[1].astype(float).to_numpy()], axis=1)
    return adata


def load_contours(csv_path, left, top):
    df = pd.read_csv(csv_path)
    df["cell_id"] = df["cell_id"].astype(str)
    geoms, ids = [], []
    for cell_id, group in df.groupby("cell_id", sort=False):
        pts = np.stack([group["vertex_x"].to_numpy() - left, group["vertex_y"].to_numpy() - top], axis=1)
        if len(pts) < 3:
            continue
        poly = Polygon(pts)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly.is_empty:
            continue
        if poly.geom_type == "MultiPolygon":
            poly = max(poly.geoms, key=lambda g: g.area)
        geoms.append(poly)
        ids.append(cell_id)
    return gpd.GeoDataFrame({"geometry": geoms}, index=pd.Index(ids, name="cell_id"))


def cluster(adata):
    adata.layers["counts"] = adata.X.copy()
    totals = np.asarray(adata.X.sum(axis=1)).ravel()
    adata = adata[totals > 0].copy()
    totals = totals[totals > 0]
    norm = sp.csr_matrix(sp.diags((np.median(totals) / totals).astype(np.float32)) @ adata.layers["counts"], dtype=np.float32)
    norm.data = np.log1p(norm.data)
    adata.X = norm
    # Use the most variable genes for PCA, to keep memory bounded for whole-transcriptome data.
    mean = np.asarray(norm.mean(axis=0)).ravel()
    sq = np.asarray(norm.multiply(norm).mean(axis=0)).ravel()
    top = np.argsort(sq - mean ** 2)[::-1][:2000]
    n_comps = int(min(30, adata.n_obs - 1, len(top) - 1))
    pcs = PCA(n_components=n_comps, random_state=0).fit_transform(norm[:, top].toarray())
    adata.obsm["X_pca"] = pcs.astype(np.float32)
    k = int(min(15, adata.n_obs - 1))
    knn = NearestNeighbors(n_neighbors=k).fit(pcs).kneighbors_graph(mode="connectivity").tocoo()
    graph = ig.Graph(n=adata.n_obs, edges=np.stack([knn.row, knn.col], axis=1).tolist(), directed=False).simplify()
    membership = np.asarray(graph.community_leiden(objective_function="modularity", resolution=0.5, n_iterations=2).membership)
    order = {c: i for i, c in enumerate(pd.Series(membership).value_counts().index)}
    adata.obs["leiden"] = pd.Categorical([str(order[c]) for c in membership], categories=[str(i) for i in range(len(order))])
    return adata


def process(results_dir, sample_id, output_path, global_left=None, global_top=None):
    mtx_dir = join(results_dir, f"{sample_id}_cell_binned")
    if not isdir(mtx_dir):
        mtx_dir = find_one([join(results_dir, "*_cell_binned")], "cell-binned MTX directory")
    contours_csv = find_one([
        join(results_dir, f"{sample_id}_Expanded_5um_cell_contour_coords.csv"),
        join(results_dir, "*cell_contour_coords.csv"),
    ], "cell contours CSV")
    ome_tiff = find_one([
        join(results_dir, f"{sample_id}.ome.tiff"),
        join(results_dir, f"{sample_id}_registered.ome.tiff"),
        join(results_dir, "*.ome.tif*"),
    ], "registered OME-TIFF")
    print(f"Inputs: {basename(mtx_dir)}, {basename(contours_csv)}, {basename(ome_tiff)}")

    image, offset = load_he_image(ome_tiff)
    if global_left is not None and global_top is not None:
        offset = (global_left, global_top)
    if offset is None:
        raise ValueError("Could not find GlobalPos_left/GlobalPos_top in the OME-TIFF; pass --global_left and --global_top.")
    left, top = offset
    print(f"H&E image {image.shape}; global offset (left, top) = ({left}, {top}) um")

    adata = load_cell_binned(mtx_dir)
    adata.obsm["spatial"] = adata.obsm["spatial"] - np.array([left, top])
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes")

    boundaries = load_contours(contours_csv, left, top)
    shared = adata.obs_names.intersection(boundaries.index)
    print(f"{len(boundaries):,} cell contours; {len(shared):,} match cells in the matrix")
    if len(shared) < 0.5 * adata.n_obs:
        raise ValueError("Fewer than half of the cells have a contour; check the cell ID format of the inputs.")
    adata = adata[shared].copy()
    adata = cluster(adata)
    boundaries = boundaries.loc[adata.obs_names]

    adata.obs["region"] = pd.Categorical(["cell_boundaries"] * adata.n_obs)
    adata.obs["cell_id"] = adata.obs_names.to_numpy()

    identity = {CS: Identity()}
    sdata = SpatialData(
        images={
            "he": Image2DModel.parse(
                image, dims=("c", "y", "x"), c_coords=["r", "g", "b"],
                scale_factors=[2, 2, 2, 2], chunks=(3, 1024, 1024), transformations=identity,
            ),
        },
        shapes={"cell_boundaries": ShapesModel.parse(boundaries, transformations=identity)},
        tables={"table": TableModel.parse(adata, region="cell_boundaries", region_key="region", instance_key="cell_id")},
    )
    sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--results_dir', type=str, required=True, help='DRAGEN StrataMap per-sample results directory (results/<SAMPLE_ID>)')
    parser.add_argument('-s', '--sample_id', type=str, required=True, help='Sample ID')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    parser.add_argument('--global_left', type=float, required=False, help='Override Global_left (um)')
    parser.add_argument('--global_top', type=float, required=False, help='Override Global_top (um)')
    args = parser.parse_args()
    process(args.results_dir, args.sample_id, args.output, args.global_left, args.global_top)
