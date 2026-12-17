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
SDATA_URL = f"{BASE_URL}/Atera_v1_WTA_S4C_Breast_Cancer_FF.spatialdata.zarr"

# Morphology image channels: (index, color).
IMAGE_CHANNELS = [
    (0, [0, 0, 255]),
    (1, [0, 255, 0]),
    (2, [255, 255, 0]),
    (3, [255, 0, 0]),
]


DESCRIPTION_MD = (
    "This dataset contains whole-transcriptome in situ gene expression of a fresh-frozen human infiltrating ductal carcinoma (breast cancer) section, profiled with 10x Genomics Atera "
    "([dataset page](https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Atera WTA human breast cancer (fresh frozen)",
        description="10x Genomics Atera whole-transcriptome in situ dataset (Atera Onboard Analysis v1.1.1), with Azimuth cell type annotations",
    )
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/morphology",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="shapes/cell_boundaries",
        # Standardized copies of the Azimuth annotation and clustering columns (see src/to_spatialdata.py).
        obs_set_paths=["tables/table/obs/cell_type", "tables/table/obs/cluster"],
        obs_set_names=["Azimuth cell type", "Cluster"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "fileUid": "cells"},
    )
    points = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/table",
        obs_points_path="points/transcripts_with_morton_codes",
        obs_points_feature_index_column="feature_name_codes",
        obs_points_morton_code_column="morton_code_2d",
        coordinate_system="global",
        coordination_values={"obsType": "point", "featureType": "gene", "fileUid": "points"},
    )
    dataset = vc.add_dataset(name="Atera WTA human breast cancer (fresh frozen)").add_object(cells).add_object(points)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True, requireShiftForMultiSelect=False)
    scatterplot = vc.add_view("scatterplot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([scatterplot], {"embeddingType": "UMAP"}, meta=False)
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
                "spatialChannelColor": [255, 255, 255],
                "obsColorEncoding": "cellSetSelection",
                "spatialSegmentationFilled": True,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    # The transcripts layer (~1 billion points) is hidden initially.
    vc.link_views_by_dict([spatial, layer_controller], {
        "pointLayer": CL([{
            "fileUid": "points",
            "obsType": "point",
            "spatialLayerOpacity": 1.0,
            "spatialLayerVisible": False,
            "obsColorEncoding": "geneSelection",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsPoints"))
    vc.link_views_by_dict([spatial, layer_controller, obs_sets, feature_list, scatterplot], {
        "obsType": "cell",
    }, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            feature_list,
            description,
            split=[6, 5, 1],
        ),
        vconcat(
            obs_sets,
            scatterplot,
        ),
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
