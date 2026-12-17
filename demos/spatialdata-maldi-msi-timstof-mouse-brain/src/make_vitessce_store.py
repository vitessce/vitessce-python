# /// script
# requires-python = ">=3.12"
# dependencies = [
#   # Match the versions that Thyra 4.9.0 writes with.
#   "spatialdata==0.8.0",
#   "anndata==0.13.4",
#   "zarr>=3.4,<3.5",
#   "scipy",
#   "scikit-learn",
# ]
# ///
"""Make a Vitessce-friendly SpatialData store from a Thyra MSI store.

A Thyra table has one row per MSI pixel and one column per m/z bin (often 10^5 bins or more),
and one polygon per pixel in a Shapes element. Both are too large to visualize directly
for a ~1.5 million pixel acquisition. Here, we:
- pick the most intense peaks of the average spectrum and sum each peak's m/z window per pixel,
  giving a (pixels x peaks) table,
- rasterize the pixels into a Labels element on the TIC image grid (one label per pixel),
  annotated by that table,
- cluster the pixels (TIC-normalized, log-transformed peak intensities) with k-means,
- keep the TIC image and the optical image that Thyra aligned to the MSI data (if any).

Output elements (fixed names, used by vitessce.template.json):
- images/background_image: the optical image that Thyra aligned the MSI data to, or the TIC image if there is none
- images/tic_image: the total ion current image
- labels/pixel_labels: MSI pixels, one label ID per pixel
- tables/msi_peaks: (pixels x peaks) intensities, annotating labels/pixel_labels
"""
import argparse
import shutil
from os.path import isdir

import anndata as ad
import numpy as np
import pandas as pd
import spatialdata as sd
import zarr
from anndata.io import read_elem, sparse_dataset
from scipy.signal import find_peaks
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import PCA
from spatialdata.models import Image2DModel, Labels2DModel, TableModel
from spatialdata.transformations import Affine, get_transformation, set_transformation
from xarray import DataArray

LABELS_NAME = "pixel_labels"
TABLE_NAME = "msi_peaks"
TIC_NAME = "tic_image"
BACKGROUND_NAME = "background_image"
# Images larger than this (in x or y) are converted to multiscale images.
MULTISCALE_THRESHOLD = 2048


def pick_peaks(avg_spectrum, num_peaks, half_window):
    # Local maxima of the average spectrum, at least one window apart, keeping the most intense.
    peak_idx, props = find_peaks(avg_spectrum, distance=2 * half_window + 1, height=0)
    order = np.argsort(props["peak_heights"])[::-1][:num_peaks]
    return np.sort(peak_idx[order])


def sum_peak_windows(X, peak_idx, half_window, n_vars, row_block=100_000):
    # X is a backed (on-disk) sparse matrix.
    values = np.zeros((X.shape[0], len(peak_idx)), dtype=np.float32)
    windows = [(max(0, p - half_window), min(n_vars, p + half_window + 1)) for p in peak_idx]
    if X.format == "csc":
        # Each contiguous column slice reads only those columns.
        for i, (lo, hi) in enumerate(windows):
            values[:, i] = np.asarray(X[:, lo:hi].sum(axis=1)).ravel()
    else:
        # CSR: read blocks of rows, and sum every window within each block.
        for r0 in range(0, X.shape[0], row_block):
            block = X[r0:r0 + row_block].tocsc()
            for i, (lo, hi) in enumerate(windows):
                values[r0:r0 + row_block, i] = np.asarray(block[:, lo:hi].sum(axis=1)).ravel()
    return values, windows


def cluster_pixels(values, tic, n_clusters):
    # TIC normalization is the usual normalization for MALDI-MSI spectra.
    has_signal = tic > 0
    norm = np.zeros_like(values)
    norm[has_signal] = values[has_signal] / tic[has_signal, None] * np.median(tic[has_signal])
    norm = np.log1p(norm)
    n_comps = min(20, values.shape[1] - 1)
    pcs = PCA(n_components=n_comps, random_state=0).fit_transform(norm[has_signal])
    km = MiniBatchKMeans(n_clusters=n_clusters, random_state=0, batch_size=10_000, n_init=3)
    clusters = np.full(values.shape[0], "no signal", dtype=object)
    clusters[has_signal] = [f"Cluster {c + 1}" for c in km.fit_predict(pcs)]
    return pd.Categorical(clusters)


def to_yx_affine(element, cs):
    # Express an element's transformation to `cs` as a (y, x) Affine, for a Labels element on the same grid.
    matrix = get_transformation(element, to_coordinate_system=cs).to_affine_matrix(
        input_axes=("y", "x"), output_axes=("y", "x")
    )
    return Affine(matrix, input_axes=("y", "x"), output_axes=("y", "x"))


def as_multiscale(image):
    if not isinstance(image, DataArray):
        # Already multiscale (a DataTree).
        return image
    if max(image.sizes["y"], image.sizes["x"]) <= MULTISCALE_THRESHOLD:
        return image
    n_levels = int(np.ceil(np.log2(max(image.sizes["y"], image.sizes["x"]) / 512)))
    return Image2DModel.parse(
        image.data,
        dims=image.dims,
        c_coords=image.coords["c"].values if "c" in image.coords else None,
        scale_factors=[2] * n_levels,
        transformations=get_transformation(image, get_all=True),
        chunks=(1, 512, 512),
    )


def rechunk_dense_X(sdata_path, table_name, n_obs):
    # One chunk per feature column, so Vitessce can load one m/z peak at a time.
    group = zarr.open_group(f"{sdata_path}/tables/{table_name}", mode="r+")
    old = group["X"]
    data = old[:]
    attrs = dict(old.attrs)
    del group["X"]
    new = group.create_array("X", shape=data.shape, dtype=data.dtype, chunks=(n_obs, 1))
    new[:] = data
    new.attrs.update(attrs)


def process(input_path, output_path, dataset_id, num_peaks, half_window, n_clusters):
    table_key = f"{dataset_id}_z0"
    tic_key = f"{dataset_id}_z0_tic"

    # Read the (large) table lazily, without spatialdata.read_zarr, which would load X into memory.
    table_group = zarr.open_group(f"{input_path}/tables/{table_key}", mode="r")
    obs = read_elem(table_group["obs"])
    var = read_elem(table_group["var"])
    avg_spectrum = np.asarray(read_elem(table_group["uns/average_spectrum"]), dtype=np.float64)
    X = sparse_dataset(table_group["X"])
    mz = var["mz"].to_numpy()
    print(f"Table {table_key}: {X.shape[0]} pixels x {X.shape[1]} m/z bins ({X.format})")

    peak_idx = pick_peaks(avg_spectrum, num_peaks, half_window)
    values, windows = sum_peak_windows(X, peak_idx, half_window, len(mz))

    # Images (lazy). Skip the per-pixel Shapes element, which is replaced by the Labels element below.
    src = sd.read_zarr(input_path, selection=("images",))
    tic_image = src.images[tic_key]
    _, ny, nx = tic_image.shape

    # Rasterize the pixels: label i + 1 for table row i, 0 for the background.
    px_x = obs["x"].to_numpy().astype(np.int64)
    px_y = obs["y"].to_numpy().astype(np.int64)
    assert px_x.min() >= 0 and px_x.max() < nx and px_y.min() >= 0 and px_y.max() < ny
    label_ids = np.arange(1, len(obs) + 1, dtype=np.uint32)
    raster = np.zeros((ny, nx), dtype=np.uint32)
    raster[px_y, px_x] = label_ids
    labels = Labels2DModel.parse(raster, dims=("y", "x"))
    for cs in get_transformation(tic_image, get_all=True).keys():
        set_transformation(labels, to_yx_affine(tic_image, cs), to_coordinate_system=cs)

    tic = obs["tic"].to_numpy().astype(np.float32) if "tic" in obs else np.asarray(X.sum(axis=1)).ravel()
    new_obs = pd.DataFrame(
        {
            "label_id": label_ids,
            "region": pd.Categorical([LABELS_NAME] * len(obs)),
            "tic": tic,
            "pixel_x": px_x,
            "pixel_y": px_y,
        },
        index=pd.Index([str(i) for i in label_ids]),
    )
    for col in ["spatial_x", "spatial_y"]:
        if col in obs:
            new_obs[col] = obs[col].to_numpy()
    if "region_number" in obs:
        new_obs["region_number"] = pd.Categorical(obs["region_number"].astype(str).to_numpy())
    new_obs["kmeans"] = cluster_pixels(values, tic, n_clusters)

    new_var = pd.DataFrame(
        {
            "mz": mz[peak_idx],
            "mz_min": [mz[lo] for lo, _ in windows],
            "mz_max": [mz[hi - 1] for _, hi in windows],
            "mean_intensity": avg_spectrum[peak_idx],
        },
        index=pd.Index([f"m/z {m:.4f}" for m in mz[peak_idx]]),
    )
    table = TableModel.parse(
        ad.AnnData(X=values, obs=new_obs, var=new_var),
        region=LABELS_NAME,
        region_key="region",
        instance_key="label_id",
    )

    images = {TIC_NAME: tic_image}
    optical = src.attrs.get("optical_images") or {}
    alignment_element = optical.get("alignment_element")
    if alignment_element and alignment_element in src.images:
        print(f"Using the optical image {alignment_element} as the background image")
        images[BACKGROUND_NAME] = as_multiscale(src.images[alignment_element])
    else:
        print("No aligned optical image, using the TIC image as the background image")
        images[BACKGROUND_NAME] = tic_image

    out = sd.SpatialData(images=images, labels={LABELS_NAME: labels}, tables={TABLE_NAME: table})
    out.attrs.update({k: v for k, v in src.attrs.items() if k.startswith("pixel_size") or k == "coordinate_systems"})

    if isdir(output_path):
        shutil.rmtree(output_path)
    out.write(output_path)
    rechunk_dense_X(output_path, TABLE_NAME, values.shape[0])
    print(f"Wrote {output_path}: {len(obs)} pixels, {len(peak_idx)} peaks")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, required=True, help='Input SpatialData .zarr store written by Thyra')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    parser.add_argument('--dataset-id', type=str, default='msi_dataset', help='Thyra dataset ID (prefix of element names)')
    parser.add_argument('--num-peaks', type=int, default=100, help='Number of peaks of the average spectrum to keep')
    parser.add_argument('--half-window', type=int, default=3, help='Half-width, in m/z bins, of the window summed around each peak')
    parser.add_argument('--n-clusters', type=int, default=10, help='Number of k-means clusters of pixels')
    args = parser.parse_args()
    process(args.input, args.output, args.dataset_id, args.num_peaks, args.half_window, args.n_clusters)
