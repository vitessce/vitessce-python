# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 validation rejects.
#   "anndata<0.13",
#   "tifffile>=2025.5.10",
#   "imagecodecs",
#   "dask",
#   "scanpy[leiden]==1.12.6",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""
Convert the outputs of the HuBMAP DeepCell/Cytokit + SPRM pipelines
(expression OME-TIFF, segmentation mask OME-TIFF, SPRM AnnData-Zarr zip)
into a single SpatialData Zarr store with:

- images/image: multiscale (pyramidal) multiplexed image (c, y, x)
- labels/cell_labels: multiscale cell segmentation bitmask
- tables/table: cell-by-marker mean intensities, annotating labels/cell_labels,
  with SPRM K-Means cluster assignments in obs, plus Leiden clusters and a UMAP
  computed here from the marker intensities. (SPRM's own t-SNE is not used.)
"""
import argparse
import re
import tempfile
import zipfile

import anndata as ad
import dask.array as da
import numpy as np
import pandas as pd
import scanpy as sc
import tifffile
import zarr
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, Labels2DModel, TableModel

LABELS_KEY = "cell_labels"
IMAGE_KEY = "image"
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
    """Lazily read the full-resolution level of an OME-TIFF as (C, Y, X) dask array, plus channel names."""
    with tifffile.TiffFile(path) as tif:
        ome = tifffile.xml2dict(tif.ome_metadata)
        series = tif.series[0]
        axes = series.axes
        shape = series.shape
    channels = ome["OME"]["Image"]
    if isinstance(channels, list):
        channels = channels[0]
    channels = channels["Pixels"]["Channel"]
    if isinstance(channels, dict):
        channels = [channels]
    names = [str(c.get("Name", f"Channel {i}")) for i, c in enumerate(channels)]

    store = tifffile.imread(path, aszarr=True, series=0, level=0)
    z = zarr.open(store, mode="r")
    # Wrap the zarr array so that spatialdata does not treat the TIFF-backed
    # store as a "backing file" of the element (it expects a store with a .root).
    arr = da.from_array(_ArrayLike(z), chunks=z.chunks, asarray=False)
    # Squeeze singleton non-YX axes (e.g. "QQYX" with shape (C, 1, Y, X)).
    keep = [i for i, (ax, n) in enumerate(zip(axes, shape)) if ax in "YX" or n > 1]
    arr = arr.reshape(tuple(shape[i] for i in keep))
    if arr.ndim == 2:
        arr = arr[np.newaxis, ...]
    assert arr.ndim == 3, f"Unexpected image shape {shape} with axes {axes}"
    if len(names) != arr.shape[0]:
        names = [f"Channel {i}" for i in range(arr.shape[0])]
    return arr, names


def make_unique(names):
    seen = {}
    result = []
    for n in names:
        if n in seen:
            seen[n] += 1
            result.append(f"{n}_{seen[n]}")
        else:
            seen[n] = 0
            result.append(n)
    return result


def scale_factors_for(shape_yx, min_size=CHUNK_SIZE):
    factors = []
    size = max(shape_yx)
    while size > min_size:
        factors.append(2)
        size = size // 2
    return factors


def slugify(name):
    return re.sub(r"[^0-9a-zA-Z]+", "_", name).strip("_").lower()


# Channels that are not cell-type markers: nuclear stains (Hoechst, DRAQ5, Ir, H3) and,
# for MIBI, elemental/background mass channels. These are excluded from the embedding.
NON_MARKER_CHANNELS = {
    "Hoechst1", "DRAQ5",
    "Au", "Ca", "Co", "Fe", "Ir", "H3", "Na", "Sc", "Si", "Ta", "background",
}


def compute_embedding(adata):
    """Compute Leiden clusters and a UMAP from the per-cell mean marker intensities."""
    markers = [v for v in adata.var_names if v not in NON_MARKER_CHANNELS]
    x = np.asarray(adata[:, markers].X, dtype=np.float64)
    # arcsinh transform with a per-marker cofactor (median of the positive values),
    # since marker intensity ranges differ widely within and across panels.
    cofactors = np.array([np.median(col[col > 0]) if np.any(col > 0) else 1.0 for col in x.T])
    emb = ad.AnnData(X=np.arcsinh(x / cofactors))
    sc.pp.scale(emb, max_value=10)
    sc.pp.pca(emb, n_comps=min(20, len(markers) - 1))
    sc.pp.neighbors(emb, n_neighbors=15)
    sc.tl.umap(emb, random_state=0)
    sc.tl.leiden(emb, resolution=1.0, flavor="igraph", n_iterations=2, random_state=0)
    leiden = pd.Categorical(
        [f"Cluster {v}" for v in emb.obs["leiden"]],
        categories=[f"Cluster {v}" for v in sorted(emb.obs["leiden"].unique(), key=int)],
    )
    return leiden, np.asarray(emb.obsm["X_umap"], dtype=np.float32)


def read_sprm_table(anndata_zip_path, tmp_dir):
    # The HuBMAP anndata-zarr zip contains the contents of an AnnData Zarr store at its root.
    with zipfile.ZipFile(anndata_zip_path) as zf:
        zf.extractall(tmp_dir)
    adata = ad.read_zarr(tmp_dir)

    # Keep only the per-cell (not nucleus/boundary) cluster assignments, with zarr-path-friendly names.
    cell_cols = [c for c in adata.obs.columns if c.startswith("Cell K-Means")]
    obs = adata.obs[cell_cols].copy()
    obs.columns = [slugify(c.removeprefix("Cell ")) for c in cell_cols]
    for col in obs.columns:
        obs[col] = pd.Categorical([f"Cluster {v}" for v in obs[col]], categories=[f"Cluster {v}" for v in sorted(obs[col].unique())])
    obs["cell_id"] = adata.obs_names.astype(int)
    obs["region"] = pd.Categorical([LABELS_KEY] * adata.n_obs)
    obs.index = adata.obs_names.astype(str)

    # X is the per-cell mean intensity of each channel (SPRM cell_channel_mean).
    new_adata = ad.AnnData(
        X=np.asarray(adata.X, dtype=np.float32),
        obs=obs,
        var=pd.DataFrame(index=make_unique([str(v) for v in adata.var_names])),
        layers={
            "cell_x_antigen_total": np.asarray(adata.layers["cell_x_antigen_total"], dtype=np.float32),
        },
        obsm={
            "spatial": np.asarray(adata.obsm["xy"], dtype=np.float32),
        },
    )
    new_adata.obs["leiden"], new_adata.obsm["X_umap"] = compute_embedding(new_adata)
    return TableModel.parse(new_adata, region=LABELS_KEY, region_key="region", instance_key="cell_id")


def main(expr_path, mask_path, anndata_zip_path, output_path, mask_channel):
    img, channel_names = read_ome_tiff(expr_path)
    if img.dtype == np.int16:
        # MIBI images are stored as int16 counts; Vitessce prefers unsigned types.
        img = da.clip(img, 0, None).astype(np.uint16)
    image = Image2DModel.parse(
        img,
        dims=("c", "y", "x"),
        c_coords=make_unique(channel_names),
        scale_factors=scale_factors_for(img.shape[1:]),
        chunks=(1, CHUNK_SIZE, CHUNK_SIZE),
    )

    mask, mask_names = read_ome_tiff(mask_path)
    mask_index = mask_names.index(mask_channel) if mask_channel in mask_names else 0
    labels = Labels2DModel.parse(
        mask[mask_index],
        dims=("y", "x"),
        scale_factors=scale_factors_for(mask.shape[1:]),
        chunks=(CHUNK_SIZE, CHUNK_SIZE),
    )

    with tempfile.TemporaryDirectory() as tmp_dir:
        table = read_sprm_table(anndata_zip_path, tmp_dir)
        sdata = SpatialData(
            images={IMAGE_KEY: image},
            labels={LABELS_KEY: labels},
            tables={"table": table},
        )
        sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--expr", required=True, help="Expression (multiplexed image) OME-TIFF")
    parser.add_argument("--mask", required=True, help="Segmentation mask OME-TIFF")
    parser.add_argument("--anndata-zip", required=True, help="SPRM AnnData-Zarr .zip")
    parser.add_argument("--mask-channel", default="cells", help="Name of the mask channel to use as cell labels")
    parser.add_argument("-o", "--output", required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    main(args.expr, args.mask, args.anndata_zip, args.output, args.mask_channel)
