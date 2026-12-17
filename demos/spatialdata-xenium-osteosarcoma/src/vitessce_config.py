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
SDATA_URL = f"{BASE_URL}/xenium_osteosarcoma_t0_b3.spatialdata.zarr"
NAME = "Xenium osteosarcoma, T0 resection block B3"
DESCRIPTION = "Sid Sijbrandij's osteosarcoma dataset (Registry of Open Data on AWS), slide 0078011, custom 428-gene panel, with Xenium Onboard Analysis clusters"
OBS_SET_PATHS = ['tables/table/obs/gene_expression_graphclust', 'tables/table/obs/gene_expression_kmeans_10_clusters']
OBS_SET_NAMES = ['Graph-based clusters (Xenium Onboard Analysis)', 'K-means, 10 clusters (Xenium Onboard Analysis)']
COORDINATE_SYSTEM = "global"
IMAGE_PATH = "images/morphology_focus"
# Initially-visible morphology image channels: (index, color).
IMAGE_CHANNELS = [[0, [0, 0, 255]], [1, [0, 255, 0]], [2, [255, 255, 0]], [3, [255, 0, 0]]]


DESCRIPTION_MD = (
    "This dataset contains in situ gene expression of an FFPE osteosarcoma section at diagnosis, profiled with 10x Genomics Xenium on a custom 428-gene panel "
    "that includes probes for the tumour's own mutations (wild-type and mutant pairs) and for T-cell receptor clonotypes. "
    "The data were shared openly by the patient: [Sid Sijbrandij's osteosarcoma dataset](https://registry.opendata.aws/sid-osteosarc/) (sample catalog: https://osteosarc.com/data/)."
)


def create_config():
    vc = VitessceConfig(schema_version="1.0.18", name=NAME, description=DESCRIPTION)
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path=IMAGE_PATH,
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="shapes/cell_boundaries",
        obs_set_paths=OBS_SET_PATHS,
        obs_set_names=OBS_SET_NAMES,
        coordinate_system=COORDINATE_SYSTEM,
        coordination_values={"obsType": "cell", "fileUid": "cells"},
    )
    points = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/table",
        obs_points_path="points/transcripts_with_morton_codes",
        coordinate_system=COORDINATE_SYSTEM,
        coordination_values={"obsType": "point", "featureType": "gene", "fileUid": "points"},
    )
    dataset = vc.add_dataset(name=NAME).add_object(cells).add_object(points)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True, requireShiftForMultiSelect=False)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "fileUid": "cells",
            "photometricInterpretation": "BlackIsZero",
            "spatialLayerOpacity": 1.0,
            "spatialLayerVisible": True,
            "imageChannel": CL([
                {
                    "spatialTargetC": c,
                    "spatialChannelColor": color,
                    "spatialChannelVisible": True,
                    "spatialChannelOpacity": 1.0,
                }
                for c, color in IMAGE_CHANNELS
            ]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "fileUid": "cells",
            "spatialLayerOpacity": 1.0,
            "spatialLayerVisible": True,
            "segmentationChannel": CL([{
                "obsType": "cell",
                "spatialChannelVisible": True,
                "spatialChannelOpacity": 0.75,
                "obsColorEncoding": "cellSetSelection",
                "spatialSegmentationFilled": True,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    # The transcripts layer is hidden initially.
    vc.link_views_by_dict([spatial, layer_controller], {
        "pointLayer": CL([{
            "fileUid": "points",
            "obsType": "point",
            "spatialLayerVisible": False,
            "obsColorEncoding": "geneSelection",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsPoints"))
    vc.link_views_by_dict([spatial, layer_controller, obs_sets, feature_list], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(layer_controller, feature_list, description, split=[6, 5, 1]),
        obs_sets,
        split=[6, 3, 3],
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
