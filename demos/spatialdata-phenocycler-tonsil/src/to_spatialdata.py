# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "spatialdata==0.7.3",
#   "anndata<0.13",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 validation rejects.
#   "tifffile>=2025.5.10",
#   "imagecodecs",
#   "zarr",
#   "dask",
#   "numpy",
#   "pandas",
# ]
# ///
"""Combine one PhenoCycler-Fusion field of view of S-BIAD2491 (slide 10, FOV 1) into a SpatialData store.

Inputs:
- the pyramidal OME-TIFF crop of the FOV (13 markers + DAPI),
- the study's Mesmer segmentation mask of the FOV (32-bit label TIFF),
- the study's per-slide AnnData (cell-by-marker intensities of both FOVs of the slide;
  obs/cellLabel is the label value in the mask, obs/FOV the field of view),
- the study's PhenoGraph clustering of the slide (clustering_results/<id>.csv,
  keyed by unit_ids = <slide>_<FOV>_<cellLabel>) and its manual cluster annotations
  (cluster_annotations.json; the clustering CSV already carries them in its annotation column).

Elements written (coordinate system "global", in image pixels; the crop records no pixel size):
- images/image: multiscale multiplexed image (c, y, x).
- labels/cell_labels: multiscale Mesmer segmentation mask.
- tables/table: cell-by-marker table annotating labels/cell_labels (instance key obs/cell_id = mask label),
  with obs/phenograph_cluster and obs/cell_type (manual annotation of the clusters).
"""
import argparse

import anndata as ad
import dask.array as da
import numpy as np
import pandas as pd
import tifffile
import zarr
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, Labels2DModel, TableModel

LABELS_KEY = "cell_labels"
CHUNK_SIZE = 512


class _ArrayLike:
    """Minimal array-like wrapper around a (TIFF-backed) zarr array."""

    def __init__(self, z):
        self._z = z
        self.shape = z.shape
        self.dtype = z.dtype
        self.ndim = len(z.shape)

    def __getitem__(self, key):
        return np.asarray(self._z[key])


def read_ome_tiff(path):
    """Lazily read the full-resolution level of an OME-TIFF as a (C, Y, X) dask array, plus channel names."""
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        axes, shape = series.axes, series.shape
        names = []
        if tif.ome_metadata:
            image = tifffile.xml2dict(tif.ome_metadata)["OME"]["Image"]
            image = image[0] if isinstance(image, list) else image
            channels = image["Pixels"].get("Channel", [])
            channels = [channels] if isinstance(channels, dict) else channels
            names = [str(c.get("Name", f"Channel {i}")) for i, c in enumerate(channels)]
    z = zarr.open(tifffile.imread(path, aszarr=True, series=0, level=0), mode="r")
    arr = da.from_array(_ArrayLike(z), chunks=z.chunks, asarray=False)
    keep = [i for i, (ax, n) in enumerate(zip(axes, shape)) if ax in "YX" or n > 1]
    arr = arr.reshape(tuple(shape[i] for i in keep))
    if arr.ndim == 2:
        arr = arr[np.newaxis, ...]
    assert arr.ndim == 3, f"Unexpected image shape {shape} with axes {axes}"
    if len(names) != arr.shape[0]:
        names = [f"Channel {i}" for i in range(arr.shape[0])]
    return arr, names


def scale_factors_for(shape_yx, min_size=CHUNK_SIZE):
    factors = []
    size = max(shape_yx)
    while size > min_size:
        factors.append(2)
        size //= 2
    return factors


def make_unique(names):
    seen = {}
    result = []
    for n in names:
        seen[n] = seen.get(n, -1) + 1
        result.append(n if seen[n] == 0 else f"{n}_{seen[n]}")
    return result


def build_table(h5ad_path, clusters_path, slide, fov, label_ids):
    adata = ad.read_h5ad(h5ad_path)
    adata = adata[adata.obs["FOV"].astype(int) == fov].copy()
    cell_ids = adata.obs["cellLabel"].astype(int).to_numpy()
    keep = np.isin(cell_ids, label_ids)
    adata = adata[keep].copy()
    cell_ids = cell_ids[keep]

    clusters = pd.read_csv(clusters_path).set_index("unit_ids")
    unit_ids = [f"{slide}_{fov}_{c}" for c in cell_ids]
    cluster_ids = clusters["cluster_ids"].reindex(unit_ids)
    annotation = clusters["annotation"].reindex(unit_ids).fillna("Unassigned").astype(str)
    cluster_names = [f"Cluster {int(c)}" if pd.notna(c) else "Unassigned" for c in cluster_ids]
    cluster_categories = [f"Cluster {c}" for c in sorted(clusters["cluster_ids"].unique())] + ["Unassigned"]

    obs = pd.DataFrame({
        "cell_id": cell_ids.astype(np.int64),
        "region": pd.Categorical([LABELS_KEY] * len(cell_ids)),
        "phenograph_cluster": pd.Categorical(cluster_names, categories=cluster_categories),
        "cell_type": pd.Categorical(annotation.to_numpy()),
        "cell_size": adata.obs["cellSize"].astype(np.int64).to_numpy(),
    }, index=pd.Index(cell_ids.astype(str)))
    table = ad.AnnData(
        X=np.asarray(adata.X, dtype=np.float32),
        obs=obs,
        # The h5ad's marker names were mangled by R (e.g., "Ki.67"); restore the hyphens.
        var=pd.DataFrame(index=pd.Index(make_unique([v.replace(".", "-") for v in adata.var_names.astype(str)]))),
        obsm={"spatial": adata.obs[["X_cent", "Y_cent"]].to_numpy(dtype=np.float32)},
    )
    return TableModel.parse(table, region=LABELS_KEY, region_key="region", instance_key="cell_id")


def main(image_path, mask_path, h5ad_path, clusters_path, slide, fov, output_path):
    img, channel_names = read_ome_tiff(image_path)
    print(f"Image {img.shape} {img.dtype}, channels: {channel_names}")
    image = Image2DModel.parse(
        img, dims=("c", "y", "x"), c_coords=make_unique(channel_names),
        scale_factors=scale_factors_for(img.shape[1:]), chunks=(1, CHUNK_SIZE, CHUNK_SIZE),
    )

    mask = tifffile.imread(mask_path).squeeze().astype(np.uint32)
    assert mask.shape == tuple(img.shape[1:]), f"Mask {mask.shape} does not match the image {img.shape}"
    label_ids = np.unique(mask)
    label_ids = label_ids[label_ids > 0]
    labels = Labels2DModel.parse(
        da.from_array(mask, chunks=(CHUNK_SIZE, CHUNK_SIZE)), dims=("y", "x"),
        scale_factors=scale_factors_for(mask.shape), chunks=(CHUNK_SIZE, CHUNK_SIZE),
    )

    table = build_table(h5ad_path, clusters_path, slide, fov, label_ids)
    print(f"{table.n_obs:,} cells in the table, {len(label_ids):,} labels in the mask")

    sdata = SpatialData(images={"image": image}, labels={LABELS_KEY: labels}, tables={"table": table})
    sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--image", required=True, help="OME-TIFF of the field of view")
    parser.add_argument("--mask", required=True, help="Mesmer segmentation mask TIFF")
    parser.add_argument("--h5ad", required=True, help="Per-slide AnnData (.h5ad) of marker intensities")
    parser.add_argument("--clusters", required=True, help="Clustering results CSV")
    parser.add_argument("--slide", type=int, required=True, help="Slide number, e.g., 10")
    parser.add_argument("--fov", type=int, required=True, help="Field of view, e.g., 1")
    parser.add_argument("-o", "--output", required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    main(args.image, args.mask, args.h5ad, args.clusters, args.slide, args.fov, args.output)
