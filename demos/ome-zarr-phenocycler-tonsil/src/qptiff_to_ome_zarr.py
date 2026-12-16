# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "ome-zarr==0.15.0",
#   "tifffile>=2025.5.10",
#   "imagecodecs",
#   "zarr",
#   "dask",
#   "numpy",
# ]
# ///
"""Convert an Akoya PhenoCycler-Fusion QPTIFF to a multiscale 2D OME-Zarr (OME-NGFF v0.4, axes cyx).

A QPTIFF stores each channel of the full-resolution scan as one TIFF page (with the marker name
in the page's ImageDescription XML), plus reduced-resolution pages; tifffile exposes them as
one CYX series with pyramid levels. Each input pyramid level is written as an output level
(levels whose downsampling factor is not a power of 2 are skipped), chunk by chunk with dask.
"""
import argparse
import re

import dask.array as da
import numpy as np
import tifffile
import zarr
from ome_zarr.format import FormatV04
from ome_zarr.writer import write_multiscale

COLORS = ["0000FF", "FF0000", "00FF00", "FFFF00", "FF00FF", "00FFFF", "FFFFFF"]


def channel_names(series):
    names = []
    for i, page in enumerate(series.pages):
        description = page.description or ""
        match = re.search(r"<Biomarker>([^<]*)</Biomarker>", description) or re.search(r"<Name>([^<]*)</Name>", description)
        names.append(match.group(1).strip() if match else f"Channel {i}")
    return names


def pixel_size_um(page):
    try:
        x_res, _ = page.get_resolution("micrometer")
        return 1.0 / x_res if x_res else 1.0
    except Exception:
        return 1.0


def main(input_path, output_path, chunk_size):
    with tifffile.TiffFile(input_path) as tif:
        series = tif.series[0]
        assert series.axes == "CYX", f"Expected CYX axes, got {series.axes}"
        names = channel_names(series)
        size = pixel_size_um(series.pages[0])
        level_shapes = [level.shape for level in series.levels]
    print(f"Channels: {names}; pixel size {size} um; levels: {level_shapes}")

    store = tifffile.imread(input_path, aszarr=True, series=0)
    group_in = zarr.open(store, mode="r")
    full_y = level_shapes[0][1]
    pyramid, scales = [], []
    for i, shape in enumerate(level_shapes):
        factor = full_y / shape[1]
        if i > 0 and abs(np.log2(factor) - round(np.log2(factor))) > 0.01:
            continue
        arr = group_in[str(i)] if isinstance(group_in, zarr.Group) else group_in
        pyramid.append(da.from_zarr(arr).rechunk((1, chunk_size, chunk_size)))
        scales.append(round(factor))
    print(f"Writing levels with downsampling factors {scales}")

    group = zarr.open_group(output_path, mode="w", zarr_format=2)
    write_multiscale(
        pyramid,
        group,
        fmt=FormatV04(),
        axes=[
            {"name": "c", "type": "channel"},
            {"name": "y", "type": "space", "unit": "micrometer"},
            {"name": "x", "type": "space", "unit": "micrometer"},
        ],
        coordinate_transformations=[[{"type": "scale", "scale": [1.0, size * s, size * s]}] for s in scales],
        storage_options=dict(chunks=(1, chunk_size, chunk_size)),
    )
    dtype_max = int(np.iinfo(pyramid[0].dtype).max) if np.issubdtype(pyramid[0].dtype, np.integer) else 1
    group.attrs["omero"] = {
        "name": "PhenoCycler",
        "rdefs": {"model": "color"},
        "channels": [
            {
                "label": name,
                "color": COLORS[i % len(COLORS)],
                "active": i < 4,
                "window": {"min": 0, "max": dtype_max, "start": 0, "end": dtype_max},
            }
            for i, name in enumerate(names)
        ],
    }
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, help="Input QPTIFF")
    parser.add_argument("-o", "--output", required=True, help="Output OME-Zarr store")
    parser.add_argument("--chunk-size", type=int, default=512, help="Chunk size along Y and X")
    args = parser.parse_args()
    main(args.input, args.output, args.chunk_size)
