# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "h5py",
#   "numpy",
#   "pandas",
#   "geopandas",
#   "pyarrow",
#   "shapely>=2",
# ]
# ///
"""Convert legacy MERSCOPE per-FOV cell boundary HDF5 files to a single GeoParquet file.

Older MERSCOPE outputs (such as the Vizgen Mouse Brain Receptor Map) store cell boundaries
as one HDF5 file per field of view (cell_boundaries/feature_data_{fov}.hdf5), with the structure
    featuredata/{cell_id}/zIndex_{z}/p_{i}/coordinates  (shape: 1 x n_vertices x 2, in micrometers)
Newer outputs (and spatialdata-io's merscope reader) use a cell_boundaries.parquet file instead.
"""
import argparse
from os import listdir
from os.path import join

import geopandas as gpd
import h5py
import numpy as np
from shapely.geometry import MultiPolygon, Polygon


def read_fov_file(path, z_index):
    cell_ids = []
    geometries = []
    with h5py.File(path, "r") as f:
        if "featuredata" not in f:
            return cell_ids, geometries
        for cell_id, cell_group in f["featuredata"].items():
            z_key = f"zIndex_{z_index}"
            if z_key not in cell_group:
                continue
            polygons = []
            for p_key in sorted(cell_group[z_key].keys()):
                coords = np.asarray(cell_group[z_key][p_key]["coordinates"][0])
                if coords.shape[0] >= 3:
                    polygon = Polygon(coords)
                    if not polygon.is_valid:
                        polygon = polygon.buffer(0)
                    if not polygon.is_empty:
                        polygons.append(polygon)
            if len(polygons) == 0:
                continue
            geometry = polygons[0] if len(polygons) == 1 else MultiPolygon(
                [g for p in polygons for g in (p.geoms if hasattr(p, "geoms") else [p])]
            )
            cell_ids.append(str(cell_id))
            geometries.append(geometry)
    return cell_ids, geometries


def convert(input_dir, output_path, z_index):
    all_cell_ids = []
    all_geometries = []
    hdf5_files = sorted(f for f in listdir(input_dir) if f.endswith(".hdf5"))
    for i, filename in enumerate(hdf5_files):
        cell_ids, geometries = read_fov_file(join(input_dir, filename), z_index)
        all_cell_ids += cell_ids
        all_geometries += geometries
        if i % 100 == 0:
            print(f"Processed {i + 1} / {len(hdf5_files)} files ({len(all_cell_ids)} cells)")

    gdf = gpd.GeoDataFrame(
        {"EntityID": all_cell_ids, "ZIndex": np.full(len(all_cell_ids), z_index, dtype=np.int32)},
        geometry=all_geometries,
    )
    # Cells on FOV borders can appear in more than one file.
    gdf = gdf.drop_duplicates(subset="EntityID", keep="first").reset_index(drop=True)
    gdf.to_parquet(output_path)
    print(f"Wrote {gdf.shape[0]} cell boundaries to {output_path}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input_dir', type=str, required=True, help='Directory of feature_data_*.hdf5 files')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output .parquet file')
    parser.add_argument('-z', '--z_index', type=int, default=3, help='Which z-plane of the boundaries to keep')
    args = parser.parse_args()
    convert(args.input_dir, args.output, args.z_index)
