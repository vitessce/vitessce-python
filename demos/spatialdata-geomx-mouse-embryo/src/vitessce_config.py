# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Build the Vitessce configuration template for this demo.

Writes vitessce.template.json, in which file URLs contain the `{{ base_url }}`
Jinja2 placeholder that ../../fill_template.py later replaces.
"""
import argparse
import json

from vitessce import (
    VitessceConfig,
    SpatialDataWrapper,
    CoordinationLevel as CL,
    get_initial_coordination_scope_prefix,
    hconcat,
    vconcat,
)

BASE_URL = "{{ base_url }}"

# Image channels: (channel index, color, contrast window, visible).
# Marker names (from the dataset README): DNA, autofluorescence, beta3-tubulin, p63.
IMAGE_CHANNELS = [
    (0, [0, 0, 255], [0, 3000], False),
    (1, [255, 255, 255], [0, 500], True),
    (2, [0, 255, 0], [0, 400], False),
    (3, [255, 0, 0], [0, 1100], False),
]


DESCRIPTION_MD = (
    "This dataset contains whole-transcriptome profiling of regions in a fixed frozen embryonic day 11 (E11) mouse embryo section, using the Bruker (NanoString) GeoMx Digital Spatial Profiler."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="GeoMx DSP mouse embryo (E11)",
        description=(
            "NanoString Spatial Organ Atlas, mouse embryonic development, scan mu_dev_E11_004: "
            "AOI polygons with Q3-normalized whole-transcriptome counts"
        ),
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/geomx_mouse_embryo_e11.spatialdata.zarr",
        image_path="images/image",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        # Areas of illumination (AOIs) as polygons.
        obs_segmentations_path="shapes/aois",
        obs_set_paths=[
            "tables/table/obs/Tissue",
            "tables/table/obs/Tissue_annotation",
            "tables/table/obs/Tissue_substructure",
            "tables/table/obs/Tissue_type",
            "tables/table/obs/p63_expression",
        ],
        obs_set_names=["Tissue", "Tissue annotation", "Tissue substructure", "Tissue type", "p63 expression"],
        coordinate_system="global",
        coordination_values={"obsType": "AOI"},
    )
    dataset = vc.add_dataset(name="GeoMx").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    heatmap = vc.add_view("heatmap", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The AOI polygons, feature list, AOI sets, and heatmap share one color encoding.
    [obs_color_encoding] = vc.add_coordination("obsColorEncoding")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([feature_list, obs_sets, heatmap], {"obsColorEncoding": obs_color_encoding}, meta=False)

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "BlackIsZero",
            "imageChannel": CL([
                {
                    "spatialTargetC": c,
                    "spatialChannelColor": color,
                    "spatialChannelWindow": window,
                    "spatialChannelVisible": visible,
                }
                for c, color, window, visible in IMAGE_CHANNELS
            ]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "segmentationChannel": CL([{
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelOpacity": 0.6,
                "spatialSegmentationFilled": True,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, heatmap], {"obsType": "AOI"}, meta=False)

    vc.layout(hconcat(
        vconcat(
            spatial,
            heatmap,
        ),
        vconcat(
            layer_controller,
            hconcat(
                feature_list,
                vconcat(
                    obs_sets,
                    description,
                    split=[5, 1],
                ),
            ),
        ),
    ))
    return vc


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", type=str, required=True, help="Output vitessce.template.json")
    args = parser.parse_args()
    config = create_config().to_dict()
    with open(args.output, "w") as f:
        json.dump(config, f, indent=2)
        f.write("\n")
