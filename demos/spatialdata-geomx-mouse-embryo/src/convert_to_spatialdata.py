# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "pandas",
#   "python-calamine",
#   "tifffile",
#   "imagecodecs",
#   "shapely",
#   "geopandas",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert one GeoMx DSP scan (OME-TIFF with ROI annotations) plus the AOI-by-gene
Q3-normalized counts into a SpatialData store.

Elements written:
- images/image: the 4-channel morphology image (multiscale).
- shapes/aois: one polygon per AOI (the ROI outline from the OME-XML; every AOI in this
  dataset is a "Full ROI" segment, i.e., AOI geometry == ROI geometry).
- tables/table: AOI-by-gene AnnData (X = log2(Q3-normalized + 1), layers/q3 = Q3-normalized counts),
  with the segment properties (tissue annotations, area, nuclei count, QC) as obs.

Coordinate system ("global"): pixels of the full-resolution scan image (about 0.4 um per pixel).
The ROI shapes in the OME-XML are already in this pixel space.
"""
import argparse
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import geopandas as gpd
import tifffile
import dask.array as da
import zarr
from anndata import AnnData
from shapely.geometry import Polygon, Point, box
from shapely import affinity
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, ShapesModel, TableModel
from spatialdata.transformations import Identity
from vitessce.data_utils import sort_var_axis

CS = "global"
NS = {"ome": "http://www.openmicroscopy.org/Schemas/OME/2016-06"}
OBS_COLUMNS = [
    "SlideName", "ScanLabel", "ROILabel", "SegmentLabel", "QCFlags",
    "AOISurfaceArea", "AOINucleiCount", "ROICoordinateX", "ROICoordinateY",
    "RawReads", "AlignedReads", "DeduplicatedReads", "SequencingSaturation",
    "Tissue_annotation", "Tissue", "p63_expression", "Tissue_substructure", "Tissue_type", "Timepoint",
    "NormalizationFactor",
]


def parse_channel_names(root):
    """Channel names like 'DNA (SYTO 13)', from the GeoMx ChannelInfo annotations."""
    annotations = {}
    for ann in root.iterfind(".//ome:StructuredAnnotations/ome:XMLAnnotation", NS):
        info = ann.find(".//ome:ChannelInfo", NS)
        if info is None:
            info = ann.find(".//ChannelInfo")
        if info is not None:
            annotations[ann.get("ID")] = {child.tag.split("}")[-1]: (child.text or "") for child in info}
    names = []
    for channel in root.iterfind(".//ome:Image/ome:Pixels/ome:Channel", NS):
        fluor = channel.get("Fluor") or channel.get("Name")
        target = None
        for ref in channel.iterfind("ome:AnnotationRef", NS):
            info = annotations.get(ref.get("ID"))
            if info is not None:
                target = info.get("BiologicalTarget")
        name = f"{target} ({fluor})" if target and target.lower() not in ("", "n/a", "none", "custom") else fluor
        names.append(name)
    # Ensure uniqueness.
    seen = {}
    unique = []
    for n in names:
        seen[n] = seen.get(n, 0) + 1
        unique.append(n if seen[n] == 1 else f"{n} {seen[n]}")
    return unique


def parse_roi_geometries(root):
    """Map ROI label (e.g., '001') to a shapely geometry (in image pixels)."""
    rois = {}
    for roi in root.iterfind("ome:ROI", NS):
        union = roi.find("ome:Union", NS)
        label = union.find("ome:Label", NS)
        if label is None:
            continue
        geom = None
        polygon = union.find("ome:Polygon", NS)
        ellipse = union.find("ome:Ellipse", NS)
        rect = union.find("ome:Rectangle", NS)
        if polygon is not None:
            pts = [tuple(map(float, p.split(","))) for p in polygon.get("Points").split()]
            geom = Polygon(pts).buffer(0)
        elif ellipse is not None:
            cx, cy = float(ellipse.get("X")), float(ellipse.get("Y"))
            rx, ry = float(ellipse.get("RadiusX")), float(ellipse.get("RadiusY"))
            geom = affinity.scale(Point(cx, cy).buffer(1.0, resolution=32), rx, ry)
        elif rect is not None:
            x, y = float(rect.get("X")), float(rect.get("Y"))
            geom = box(x, y, x + float(rect.get("Width")), y + float(rect.get("Height")))
        if geom is None:
            raise ValueError(f"ROI {label.get('Text')} has no Polygon, Ellipse, or Rectangle shape.")
        rois[label.get("Text")] = geom
    return rois


def load_image(ome_tiff_path):
    with tifffile.TiffFile(ome_tiff_path) as tif:
        series = tif.series[0]
        assert series.axes == "CYX", series.axes
        store = series.aszarr(level=0)
        arr = da.from_zarr(zarr.open(store, mode="r")).rechunk((1, 1024, 1024))
        arr = arr.compute()  # ~2 GB (uint16) for a 16384 x 16384 x 4 scan.
        ome_xml = tif.ome_metadata
    return arr, ome_xml


def load_table(xlsx_path, scan_label):
    segments = pd.read_excel(xlsx_path, sheet_name="SegmentProperties", engine="calamine")
    segments = segments[segments["ScanLabel"] == scan_label].copy()
    segments.index = segments["SegmentDisplayName"].astype(str)
    counts = pd.read_excel(xlsx_path, sheet_name="TargetCountMatrix", engine="calamine").set_index("TargetName")
    counts = counts[segments.index]
    targets = pd.read_excel(xlsx_path, sheet_name="TargetProperties", engine="calamine").set_index("TargetName")

    obs = segments[[c for c in OBS_COLUMNS if c in segments.columns]].copy()
    obs["ROILabel"] = obs["ROILabel"].astype(int).map(lambda v: f"{v:03d}")
    for col in obs.columns:
        if obs[col].dtype == object or col == "ROILabel":
            obs[col] = pd.Categorical(obs[col].fillna("NA").astype(str))
    var = targets.reindex(counts.index)
    var = var[[c for c in ["HUGOSymbol", "TargetGroup", "CodeClass"] if c in var.columns]].astype(str)
    var.index.name = None

    q3 = counts.T.to_numpy(dtype=np.float32)
    adata = AnnData(X=np.log2(q3 + 1.0), obs=obs, var=var)
    adata.layers["q3"] = q3

    # Order the var axis by hierarchical clustering of the genes,
    # so that genes with similar expression are adjacent in the heatmap.
    adata = adata[:, sort_var_axis(adata.X, adata.var.index)].copy()

    return adata


def process(ome_tiff_path, xlsx_path, scan_label, output_path, channel_names=None):
    image, ome_xml = load_image(ome_tiff_path)
    root = ET.fromstring(ome_xml)
    if channel_names is None:
        channel_names = parse_channel_names(root)
    assert len(channel_names) == image.shape[0], (channel_names, image.shape)
    print(f"Image {image.shape} {image.dtype}; channels: {channel_names}")

    rois = parse_roi_geometries(root)
    adata = load_table(xlsx_path, scan_label)
    print(f"{adata.n_obs} AOIs x {adata.n_vars} targets; {len(rois)} ROIs in the OME-XML")

    # Every AOI here is a "Full ROI" segment, so we use the ROI outline as the AOI geometry.
    missing = set(adata.obs["ROILabel"].astype(str)) - set(rois.keys())
    assert not missing, f"AOIs without an ROI shape: {missing}"
    geoms = [rois[label] for label in adata.obs["ROILabel"].astype(str)]
    aois = gpd.GeoDataFrame({"geometry": geoms}, index=pd.Index(adata.obs_names, name="aoi_id"))

    adata.obs["region"] = pd.Categorical(["aois"] * adata.n_obs)
    adata.obs["aoi_id"] = adata.obs_names.to_numpy()
    centroids = aois.geometry.centroid
    adata.obsm["spatial"] = np.stack([centroids.x.to_numpy(), centroids.y.to_numpy()], axis=1)

    identity = {CS: Identity()}
    sdata = SpatialData(
        images={
            "image": Image2DModel.parse(
                image, dims=("c", "y", "x"), c_coords=channel_names,
                scale_factors=[2, 2, 2, 2, 2], chunks=(1, 1024, 1024), transformations=identity,
            ),
        },
        shapes={"aois": ShapesModel.parse(aois, transformations=identity)},
        tables={"table": TableModel.parse(adata, region="aois", region_key="region", instance_key="aoi_id")},
    )
    sdata.write(output_path, overwrite=True)
    print(sdata)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--image', type=str, required=True, help='GeoMx OME-TIFF for one scan')
    parser.add_argument('-c', '--counts', type=str, required=True, help='Export4_NormalizationQ3.xlsx')
    parser.add_argument('-s', '--scan', type=str, required=True, help='Scan label, e.g., mu_dev_E11_004')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    parser.add_argument('--channel_names', type=str, required=False, help='Comma-separated channel names, overriding the names derived from the OME-XML')
    args = parser.parse_args()
    channel_names = args.channel_names.split(",") if args.channel_names else None
    process(args.image, args.counts, args.scan, args.output, channel_names=channel_names)
