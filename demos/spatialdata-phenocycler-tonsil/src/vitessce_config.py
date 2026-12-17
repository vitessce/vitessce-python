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
SDATA_URL = f"{BASE_URL}/phenocycler_tonsil_slide10_fov1.spatialdata.zarr"

# Initially-visible image channels: (channel index, color).
# The channel order follows the OME-TIFF; index 0 is assumed to be DAPI.
IMAGE_CHANNELS = [
    (0, [0, 0, 255]),
    (1, [255, 0, 0]),
    (2, [0, 255, 0]),
]


DESCRIPTION_MD = (
    "This dataset contains multiplexed immunofluorescence imaging of FFPE human tonsil, profiled with Akoya PhenoCycler-Fusion, "
    "with the study's Mesmer cell segmentation, PhenoGraph clusters, and manual cluster annotations. "
    "The data are from [Lee et al., BioImage Archive S-BIAD2491](https://doi.org/10.6019/S-BIAD2491)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="PhenoCycler-Fusion human tonsil (S-BIAD2491, slide 10 FOV 1)",
        description="Mesmer segmentation with PhenoGraph clusters and manual annotations",
    )
    wrapper = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/image",
        table_path="tables/table",
        region="cell_labels",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="labels/cell_labels",
        obs_set_paths=["tables/table/obs/cell_type", "tables/table/obs/phenograph_cluster"],
        obs_set_names=["Cell type (cluster annotation)", "PhenoGraph cluster"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "featureType": "marker"},
    )
    dataset = vc.add_dataset(name="PhenoCycler tonsil").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    heatmap = vc.add_view("heatmap", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    feature_type, obs_color_encoding = vc.add_coordination("featureType", "obsColorEncoding")
    feature_type.set_value("marker")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([spatial, layer_controller], {"featureType": feature_type}, meta=False)
    vc.link_views_by_dict([feature_list, obs_sets, obs_set_sizes, heatmap], {
        "featureType": feature_type,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "BlackIsZero",
            "spatialLayerOpacity": 1.0,
            "imageChannel": CL([
                {
                    "spatialTargetC": c,
                    "spatialChannelColor": color,
                    "spatialChannelVisible": True,
                }
                for c, color in IMAGE_CHANNELS
            ]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "spatialLayerVisible": True,
            "spatialLayerOpacity": 1.0,
            "segmentationChannel": CL([{
                "obsType": "cell",
                "featureType": feature_type,
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelVisible": True,
                "spatialSegmentationFilled": False,
                "spatialSegmentationStrokeWidth": 1.0,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, obs_set_sizes, heatmap], {"obsType": "cell"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            spatial,
            vconcat(layer_controller, feature_list, description, split=[5, 4, 1]),
            vconcat(obs_sets, obs_set_sizes),
            split=[6, 3, 3],
        ),
        heatmap,
        split=[7, 5],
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
