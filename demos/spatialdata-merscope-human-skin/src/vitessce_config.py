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
SDATA_URL = f"{BASE_URL}/merscope_human_skin_region_0.spatialdata.zarr"
# Element names written by spatialdata-io's merscope reader (slide "skin", region "region_0", z-plane 3).
DATASET_ID = "skin_region_0"

# Initially-visible mosaic channels: (index, color). Two of the five stains are shown;
# the others can be turned on in the layer controller.
IMAGE_CHANNELS = [
    (0, [0, 0, 255]),
    (1, [0, 255, 0]),
]


DESCRIPTION_MD = (
    "This dataset contains spatial transcriptomics (499-gene panel) of normal adult human skin, profiled with Vizgen MERSCOPE (MERFISH), with the study's Baysor cell segmentation. "
    "The data are described in [Restrepo et al., Nature Genetics 2026](https://doi.org/10.1038/s41588-026-02552-8) "
    "and were obtained from the BioImage Archive ([S-BIAD2376](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD2376)). "
    "Leiden clusters were computed in the processing script."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="MERSCOPE human skin (S-BIAD2376)",
        description="Restrepo et al. 2026 skin census, region_0 with Baysor segmentation and Leiden clusters computed in the processing script",
    )
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path=f"images/{DATASET_ID}_z3",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path=f"shapes/{DATASET_ID}_polygons",
        obs_set_paths=["tables/table/obs/leiden"],
        obs_set_names=["Leiden"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "fileUid": "cells"},
    )
    points = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/table",
        obs_points_path="points/transcripts_with_morton_codes",
        obs_points_feature_index_column="gene_codes",
        obs_points_morton_code_column="morton_code_2d",
        coordinate_system="global",
        coordination_values={"obsType": "point", "featureType": "gene", "fileUid": "points"},
    )
    dataset = vc.add_dataset(name="MERSCOPE human skin").add_object(cells).add_object(points)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True, requireShiftForMultiSelect=False)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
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
    vc.link_views_by_dict([spatial, layer_controller, obs_sets, feature_list, scatterplot], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(layer_controller, feature_list, description, split=[6, 5, 1]),
        vconcat(obs_sets, scatterplot),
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
