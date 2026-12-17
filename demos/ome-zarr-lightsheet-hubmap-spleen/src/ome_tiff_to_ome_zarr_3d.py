# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "ome-zarr==0.15.0",
#   "tifffile>=2025.5.10",
#   "imagecodecs",
#   "numpy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""
Convert a (pyramidal) 3D light-sheet OME-TIFF (single channel, ZYX) into a
multiscale 3D OME-Zarr (OME-NGFF v0.4, axes czyx), downsampling by 2 along
Z, Y, and X at each successive resolution level (suitable for volume rendering).

To keep the output size manageable, the full-resolution level of the output
is read from a lower-resolution level of the input OME-TIFF pyramid
(--source-level, default 1 = 2x XY downsampling of the original acquisition).
"""
import argparse

import numpy as np
import tifffile
import zarr
from ome_zarr.format import FormatV04
from ome_zarr.writer import write_multiscale


def downsample_2x(arr):
    """2x2x2 mean downsampling of a ZYX array (trailing odd planes/rows/cols are dropped)."""
    z, y, x = (s // 2 * 2 for s in arr.shape)
    arr = arr[:z, :y, :x].astype(np.float32)
    out = arr.reshape(z // 2, 2, y // 2, 2, x // 2, 2).mean(axis=(1, 3, 5))
    return out


def get_physical_sizes(tif):
    pixels = tifffile.xml2dict(tif.ome_metadata)["OME"]["Image"]
    if isinstance(pixels, list):
        pixels = pixels[0]
    pixels = pixels["Pixels"]
    return (
        float(pixels.get("PhysicalSizeZ", 1.0)),
        float(pixels.get("PhysicalSizeY", 1.0)),
        float(pixels.get("PhysicalSizeX", 1.0)),
    )


def main(input_path, output_path, source_level, num_levels, channel_name, chunk_size):
    with tifffile.TiffFile(input_path) as tif:
        series = tif.series[0]
        assert series.axes == "ZYX", f"Expected ZYX axes, got {series.axes}"
        print("Input pyramid levels:", [lvl.shape for lvl in series.levels])
        level0_shape = series.levels[0].shape
        source = series.levels[source_level]
        arr = source.asarray()
        size_z, size_y, size_x = get_physical_sizes(tif)

    # Physical pixel size of the chosen source level (only Y and X are downsampled in the input pyramid).
    size_y *= level0_shape[1] / arr.shape[1]
    size_x *= level0_shape[2] / arr.shape[2]
    print(f"Source level {source_level}: shape {arr.shape}, voxel size (um) z={size_z}, y={size_y:.4f}, x={size_x:.4f}")

    dtype = arr.dtype
    pyramid = [arr]
    for _ in range(1, num_levels):
        pyramid.append(downsample_2x(pyramid[-1]).astype(dtype))
    # Add the channel axis.
    pyramid = [level[np.newaxis, ...] for level in pyramid]
    for i, level in enumerate(pyramid):
        print(f"Output level {i}: {level.shape}")

    coordinate_transformations = [
        [{"type": "scale", "scale": [1.0, size_z * 2 ** i, size_y * 2 ** i, size_x * 2 ** i]}]
        for i in range(num_levels)
    ]

    # Contrast limits from a low-resolution level.
    lo, hi = np.percentile(pyramid[-1], [0.5, 99.9])
    dtype_max = int(np.iinfo(dtype).max)

    group = zarr.open_group(output_path, mode="w", zarr_format=2)
    write_multiscale(
        pyramid,
        group,
        fmt=FormatV04(),
        axes=[
            {"name": "c", "type": "channel"},
            {"name": "z", "type": "space", "unit": "micrometer"},
            {"name": "y", "type": "space", "unit": "micrometer"},
            {"name": "x", "type": "space", "unit": "micrometer"},
        ],
        coordinate_transformations=coordinate_transformations,
        storage_options=dict(chunks=(1, chunk_size, chunk_size, chunk_size)),
        name=channel_name,
    )
    # write_multiscale does not persist the "omero" metadata, so add it explicitly.
    omero = {
        "name": channel_name,
        "rdefs": {"model": "greyscale"},
        "channels": [{
            "label": channel_name,
            "color": "FFFFFF",
            "active": True,
            "window": {"min": 0, "max": dtype_max, "start": int(lo), "end": int(hi)},
        }],
    }
    group.attrs["omero"] = omero
    print(f"Wrote {output_path}; suggested contrast window: [{int(lo)}, {int(hi)}]")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, help="Input pyramidal ZYX OME-TIFF")
    parser.add_argument("-o", "--output", required=True, help="Output OME-Zarr store")
    parser.add_argument("--source-level", type=int, default=1, help="Input pyramid level to use as the output full resolution")
    parser.add_argument("--num-levels", type=int, default=4, help="Number of output resolution levels")
    parser.add_argument("--channel-name", default="Channel 0", help="Channel label for the omero metadata")
    parser.add_argument("--chunk-size", type=int, default=128, help="Chunk size along each of Z, Y, X")
    args = parser.parse_args()
    main(args.input, args.output, args.source_level, args.num_levels, args.channel_name, args.chunk_size)
