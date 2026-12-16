# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scikit-learn",
#   "igraph",
#   "scipy",
#   "dask",
#   "pillow",
#   "tifffile",
#   "imagecodecs",
#   "pyarrow",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert one section of the CosMx SMI NSCLC "flat files" export to a SpatialData store.

Elements written:
- images/composite: the per-FOV CellComposite RGB images stitched into one multiscale image.
- labels/cell_labels: the per-FOV CellLabels segmentation masks (filled) stitched into one
  multiscale label image. Each cell's label value is fov * FOV_LABEL_OFFSET + cell_ID.
- points/transcripts: all transcripts, morton-sorted for tiled access in Vitessce.
- tables/table: cell-by-gene AnnData (X = log-normalized, layers/counts = raw counts),
  with the cell metadata and Leiden clusters; annotates labels/cell_labels
  (instance key: obs/label_id).

Coordinate system ("global"): pixels of the stitched image (0.18 um per pixel).
CosMx global coordinates count y upwards (within a FOV, the local y of a pixel in image row r
is FOV_HEIGHT - r), whereas image rows count downwards. To display the images as acquired,
we use X = x_global_px - x_min and Y = y_top - y_global_px, where y_top is the top edge of the
top-most FOV. The script checks this against the label masks (mask centroids vs. the metadata).
"""
import argparse
import tempfile
from os.path import join

import dask
import numpy as np
import pandas as pd
import igraph as ig
import scipy.sparse as sp
from scipy import ndimage
import tifffile
import dask.array as da
import dask.dataframe as dd
from anndata import AnnData
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from PIL import Image
from spatialdata import SpatialData, read_zarr
from spatialdata.models import Image2DModel, Labels2DModel, PointsModel, TableModel
from spatialdata.transformations import Identity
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

FOV_W, FOV_H = 5472, 3648  # CosMx FOV size in pixels.
# Label value of a cell in the stitched label image: fov * FOV_LABEL_OFFSET + (per-FOV) cell_ID.
FOV_LABEL_OFFSET = 100_000
CS = "global"
NON_GENE_PREFIXES = ("NegPrb", "SystemControl", "FalseCode")


def cell_key(fov, cell_id):
    return f"{int(fov)}_{int(cell_id)}"


def label_id(fov, cell_id):
    return int(fov) * FOV_LABEL_OFFSET + int(cell_id)


def load_fov_positions(flat_dir, section):
    pos = pd.read_csv(join(flat_dir, f"{section}_fov_positions_file.csv"))
    pos["fov"] = pos["fov"].astype(int)
    return pos.set_index("fov")


def frame_from_positions(pos):
    x_min = pos["x_global_px"].min()
    y_top = pos["y_global_px"].max() + FOV_H
    width = int(np.ceil(pos["x_global_px"].max() - x_min)) + FOV_W
    height = int(np.ceil(y_top - pos["y_global_px"].min()))
    return x_min, y_top, width, height


def fov_offsets(row, x_min, y_top):
    # (column, row) of the FOV's top-left pixel within the stitched image.
    return int(round(row["x_global_px"] - x_min)), int(round(y_top - (row["y_global_px"] + FOV_H)))


def stitch_composite(flat_dir, pos, x_min, y_top, width, height):
    canvas = np.zeros((height, width, 3), dtype=np.uint8)
    for fov, row in pos.iterrows():
        img = np.asarray(Image.open(join(flat_dir, "CellComposite", f"CellComposite_F{fov:03d}.jpg")).convert("RGB"))
        assert img.shape[:2] == (FOV_H, FOV_W), img.shape
        ox, oy = fov_offsets(row, x_min, y_top)
        canvas[oy:oy + FOV_H, ox:ox + FOV_W] = img
    return np.moveaxis(canvas, -1, 0)  # (c, y, x)


def stitch_labels(flat_dir, pos, x_min, y_top, width, height, meta, cell_keys):
    """Stitch the per-FOV CellLabels masks into one label image, like stitch_composite.

    Label values are made unique across FOVs (see label_id).
    Cells that are not in `cell_keys` (i.e., not in the table) are removed from the masks.
    """
    canvas = np.zeros((height, width), dtype=np.uint32)
    offsets = []
    for fov, row in pos.iterrows():
        labels = tifffile.imread(join(flat_dir, "CellLabels", f"CellLabels_F{fov:03d}.tif")).astype(np.uint32)
        assert labels.shape == (FOV_H, FOV_W), labels.shape
        assert labels.max() < FOV_LABEL_OFFSET
        ox, oy = fov_offsets(row, x_min, y_top)

        # Orientation check on a sample of cells: mask centroid vs. metadata center.
        fov_meta = meta[meta["fov"] == fov].set_index("cell_ID")
        sample = [v for v in np.unique(labels)[1:201] if v in fov_meta.index]
        for value, (cy, cx) in zip(sample, ndimage.center_of_mass(labels > 0, labels, sample)):
            m = fov_meta.loc[value]
            offsets.append(np.hypot(ox + cx - (m["CenterX_global_px"] - x_min), oy + cy - (y_top - m["CenterY_global_px"])))

        local_ids = np.unique(labels)
        local_ids = local_ids[local_ids > 0]
        keep = np.array([cell_key(fov, v) in cell_keys for v in local_ids], dtype=bool)
        labels[~np.isin(labels, local_ids[keep])] = 0
        canvas[oy:oy + FOV_H, ox:ox + FOV_W] = np.where(labels > 0, labels + fov * FOV_LABEL_OFFSET, 0)
    med = float(np.median(offsets))
    print(f"Median distance between mask centroids and metadata cell centers: {med:.2f} px")
    assert med < 10, "Label masks do not line up with the cell metadata; check the y-axis orientation."

    # Overlapping FOVs overwrite each other (as in stitch_composite), so collect the remaining cells.
    present = set()
    for fov, row in pos.iterrows():
        ox, oy = fov_offsets(row, x_min, y_top)
        present.update(np.unique(canvas[oy:oy + FOV_H, ox:ox + FOV_W]).tolist())
    present.discard(0)
    return canvas, present


def build_table(flat_dir, section, x_min, y_top, tx_targets):
    expr = pd.read_csv(join(flat_dir, f"{section}_exprMat_file.csv"))
    expr = expr[expr["cell_ID"] != 0]  # cell_ID 0 sums the transcripts outside of cells.
    meta = pd.read_csv(join(flat_dir, f"{section}_metadata_file.csv"))
    meta["fov"] = meta["fov"].astype(int)
    meta.index = [cell_key(f, c) for f, c in zip(meta["fov"], meta["cell_ID"])]
    obs_index = [cell_key(f, c) for f, c in zip(expr["fov"], expr["cell_ID"])]
    meta = meta.loc[obs_index]

    gene_cols = [c for c in expr.columns if c not in ("fov", "cell_ID") and not c.startswith(NON_GENE_PREFIXES)]
    # The exprMat column names were mangled by R (e.g., "HLA.A"); use the transcript file's names (e.g., "HLA-A").
    def fix_name(col):
        if col in tx_targets:
            return col
        alt = col.replace(".", "-")
        return alt if alt in tx_targets else col
    var_names = [fix_name(c) for c in gene_cols]

    counts = sp.csr_matrix(expr[gene_cols].to_numpy(dtype=np.float32))
    obs = meta.drop(columns=["fov", "cell_ID"]).copy()
    obs.insert(0, "fov", pd.Categorical(meta["fov"].astype(str)))
    obs.insert(1, "fov_cell_ID", meta["cell_ID"].astype(int).to_numpy())
    obs["region"] = pd.Categorical(["cell_labels"] * len(obs))
    obs["cell_id"] = obs.index.to_numpy()
    obs["label_id"] = np.array([label_id(f, c) for f, c in zip(meta["fov"], meta["cell_ID"])], dtype=np.int64)
    adata = AnnData(X=counts, obs=obs, var=pd.DataFrame(index=pd.Index(var_names)))
    adata.obs_names = pd.Index(obs_index)
    adata.obsm["spatial"] = np.stack([
        meta["CenterX_global_px"].to_numpy() - x_min,
        y_top - meta["CenterY_global_px"].to_numpy(),
    ], axis=1)

    # Basic clustering for cell sets: log-normalization, PCA, kNN graph, and Leiden (via igraph).
    # (Done without scanpy to avoid its numba/scipy version constraints.)
    adata.layers["counts"] = adata.X.copy()
    totals = np.asarray(adata.X.sum(axis=1)).ravel()
    adata = adata[totals > 0].copy()
    totals = totals[totals > 0]
    target_sum = np.median(totals)
    norm = sp.diags((target_sum / totals).astype(np.float32)) @ adata.layers["counts"]
    norm = sp.csr_matrix(norm, dtype=np.float32)
    norm.data = np.log1p(norm.data)
    adata.X = norm
    pcs = PCA(n_components=30, random_state=0).fit_transform(norm.toarray())
    adata.obsm["X_pca"] = pcs.astype(np.float32)
    knn = NearestNeighbors(n_neighbors=15).fit(pcs).kneighbors_graph(mode="connectivity").tocoo()
    graph = ig.Graph(n=adata.n_obs, edges=np.stack([knn.row, knn.col], axis=1).tolist(), directed=False).simplify()
    partition = graph.community_leiden(objective_function="modularity", resolution=1.0, n_iterations=2)
    membership = np.asarray(partition.membership)
    # Order clusters by size (0 = largest).
    order = {c: i for i, c in enumerate(pd.Series(membership).value_counts().index)}
    adata.obs["leiden"] = pd.Categorical([str(order[c]) for c in membership], categories=[str(i) for i in range(len(order))])
    return adata, meta


def load_transcripts(flat_dir, section, x_min, y_top):
    tx = pd.read_csv(
        join(flat_dir, f"{section}_tx_file.csv"),
        usecols=["fov", "cell_ID", "x_global_px", "y_global_px", "z", "target", "CellComp"],
        engine="pyarrow",
    )
    df = pd.DataFrame({
        "x": (tx["x_global_px"].to_numpy() - x_min).astype(np.float32),
        "y": (y_top - tx["y_global_px"].to_numpy()).astype(np.float32),
        # Named z_slice (rather than z) so that the points are treated as 2D.
        "z_slice": tx["z"].astype(np.int16).to_numpy(),
        "fov": tx["fov"].astype(np.int16).to_numpy(),
        "cell_id": np.where(
            tx["cell_ID"].to_numpy() == 0,
            "",
            tx["fov"].astype(str).to_numpy() + "_" + tx["cell_ID"].astype(str).to_numpy(),
        ),
        "target": tx["target"].astype(str).to_numpy(),
        "CellComp": tx["CellComp"].astype(str).to_numpy(),
    })
    return df


def process(flat_dir, section, output_path):
    pos = load_fov_positions(flat_dir, section)
    x_min, y_top, width, height = frame_from_positions(pos)
    print(f"{len(pos)} FOVs; stitched image is {width} x {height} px")

    tx = load_transcripts(flat_dir, section, x_min, y_top)
    print(f"{len(tx):,} transcripts")
    tx_targets = set(tx["target"].unique())

    adata, meta = build_table(flat_dir, section, x_min, y_top, tx_targets)
    print(f"{adata.n_obs:,} cells x {adata.n_vars} genes; {adata.obs['leiden'].nunique()} Leiden clusters")

    labels, present = stitch_labels(flat_dir, pos, x_min, y_top, width, height, meta, set(adata.obs_names))
    # Keep only cells that are in the label image.
    adata = adata[adata.obs["label_id"].isin(present).to_numpy()].copy()
    print(f"{adata.n_obs:,} cells in the label image")

    image = stitch_composite(flat_dir, pos, x_min, y_top, width, height)

    identity = {CS: Identity()}
    sdata = SpatialData(
        images={
            "composite": Image2DModel.parse(
                image, dims=("c", "y", "x"), c_coords=["r", "g", "b"],
                scale_factors=[2, 2, 2, 2, 2], chunks=(3, 1024, 1024), transformations=identity,
            ),
        },
        labels={
            "cell_labels": Labels2DModel.parse(
                da.from_array(labels, chunks=(1024, 1024)), dims=("y", "x"),
                scale_factors=[2, 2, 2, 2, 2], chunks=(1024, 1024), transformations=identity,
            ),
        },
        tables={"table": TableModel.parse(adata, region="cell_labels", region_key="region", instance_key="label_id")},
    )
    sdata.points["transcripts"] = PointsModel.parse(
        dd.from_pandas(tx, npartitions=max(1, len(tx) // 2_000_000)),
        feature_key="target", instance_key="cell_id", transformations=identity,
    )

    # Make the points ready for tiled access.
    # References:
    # - https://vitessce.io/docs/data-troubleshooting/#points
    # - ../spatialdata-xenium-rep1/src/morton_sort_points.py
    sdata = sdata_morton_sort_points(sdata, "transcripts")
    ddf = sdata_points_process_columns(sdata, "transcripts", var_name_col="target", table_name="table")
    if "transform" in ddf.attrs:
        del ddf.attrs["transform"]
    sdata.points["transcripts"] = PointsModel.parse(ddf, feature_key="target", instance_key="cell_id", transformations=identity)

    sdata.write(output_path, overwrite=True)
    sdata = read_zarr(output_path)
    sdata_points_modify_row_group_size(sdata, "transcripts", row_group_size=25_000)
    print(sdata)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input_dir', type=str, required=True, help='The <section>-Flat_files_and_images directory')
    parser.add_argument('-s', '--section', type=str, required=True, help='The section name, e.g., Lung9_Rep1')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    process(args.input_dir, args.section, args.output)
