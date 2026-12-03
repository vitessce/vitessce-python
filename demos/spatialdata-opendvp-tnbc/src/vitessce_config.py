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

NAME = "openDVP tutorial dataset (TNBC, Deep Visual Proteomics)"
DESCRIPTION = (
    "Multiplexed immunofluorescence image of a triple-negative breast cancer subset with cell segmentation, "
    "openDVP gating-based phenotypes, and laser microdissection regions with their DIA-NN proteomics "
    "(Zenodo 10.5281/zenodo.15830141)"
)
SDATA_URL = f"{BASE_URL}/opendvp_tnbc.spatialdata.zarr"

# Initially-visible image channels: (channel index, color, contrast window).
# Channel names (from quant.csv): 750_bg, 647_bg, 555_bg, 488_bg, DAPI_bg, Vimentin, CD3e, panCK,
# CD8, DAPI_1, COL1A1, CD20, CD68, Ki67, DAPI_2.
IMAGE_CHANNELS = [
    (9, [0, 0, 255], [0, 60]),  # DAPI_1
    (7, [255, 255, 0], [0, 70]),  # panCK
    (6, [255, 0, 0], [0, 30]),  # CD3e
    (10, [0, 255, 0], [10, 50]),  # COL1A1
    (11, [255, 0, 255], [0, 40]),  # CD20
]
RCN_SET_NAME = "Recurrent cellular neighborhood"
RCN_COLORS = [
    ("Tumor enriched", [255, 0, 0]),
    ("Immune enriched", [0, 255, 255]),
]


def create_config():
    vc = VitessceConfig(schema_version="1.0.18", name=NAME, description=DESCRIPTION)
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/image",
        table_path="tables/table",
        region="cell_labels",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="labels/cell_labels",
        obs_set_paths=["tables/table/obs/phenotype", "tables/table/obs/leiden", "tables/table/obs/artefact"],
        obs_set_names=["Phenotype (openDVP gating)", "Leiden", "Artefact annotation"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "featureType": "marker", "fileUid": "cells"},
    )
    lmd_regions = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/proteomics",
        region="lmd_regions",
        obs_feature_matrix_path="tables/proteomics/X",
        obs_segmentations_path="shapes/lmd_regions",
        obs_set_paths=["tables/proteomics/obs/recurrent_cellular_neighborhood", "tables/proteomics/obs/sample"],
        obs_set_names=[RCN_SET_NAME, "Proteomics sample"],
        coordinate_system="global",
        coordination_values={"obsType": "LMD region", "featureType": "protein", "fileUid": "lmd_regions"},
    )

    # TODO: remove the artefact stuff (Data configuration part and visualization/link_views configuration parts)
    artefacts = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/artefact_annotations",
        region="artefacts",
        obs_segmentations_path="shapes/artefacts",
        obs_set_paths=["tables/artefact_annotations/obs/artefact_class"],
        obs_set_names=["Artefact class"],
        coordinate_system="global",
        coordination_values={"obsType": "artefact", "fileUid": "artefacts"},
    )
    dataset = vc.add_dataset(name=NAME).add_object(cells).add_object(lmd_regions).add_object(artefacts)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    cell_features = vc.add_view("featureList", dataset=dataset).set_props(title="Markers")
    cell_sets = vc.add_view("obsSets", dataset=dataset).set_props(title="Cell sets")
    umap = vc.add_view("scatterplot", dataset=dataset)
    cell_heatmap = vc.add_view("heatmap", dataset=dataset).set_props(title="Cells (gate-rescaled marker intensity)")
    protein_features = vc.add_view("featureList", dataset=dataset).set_props(title="Proteins")
    region_sets = vc.add_view("obsSets", dataset=dataset).set_props(title="LMD regions")
    protein_heatmap = vc.add_view("heatmap", dataset=dataset).set_props(title="LMD regions (log2 protein intensity)")

    vc.link_views([umap], ["embeddingType"], ["UMAP"])

    # Cells: the segmentation channel, marker list, cell sets, UMAP, and heatmap share the
    # feature type (markers, not genes), the feature selection, and the color encoding.
    cell_obs_type, cell_feature_type, cell_feature_selection, cell_color = vc.add_coordination(
        "obsType", "featureType", "featureSelection", "obsColorEncoding",
    )
    cell_obs_type.set_value("cell")
    cell_feature_type.set_value("marker")
    cell_feature_selection.set_value(None)
    cell_color.set_value("cellSetSelection")
    for view in [cell_features, cell_sets, umap, cell_heatmap]:
        view.use_coordination(cell_obs_type, cell_feature_type, cell_feature_selection, cell_color)

    # LMD regions: likewise, for the proteomics of the microdissected regions.
    # The LMD regions are initially colored by their recurrent cellular neighborhood
    # (with the colors of the QuPath classes in collection_shapes.geojson).
    (
        region_obs_type, protein_feature_type, protein_feature_selection, region_color,
        region_set_selection, region_set_color,
    ) = vc.add_coordination(
        "obsType", "featureType", "featureSelection", "obsColorEncoding", "obsSetSelection", "obsSetColor",
    )
    region_obs_type.set_value("LMD region")
    protein_feature_type.set_value("protein")
    protein_feature_selection.set_value(None)
    region_color.set_value("cellSetSelection")
    region_set_selection.set_value([[RCN_SET_NAME, name] for name, _ in RCN_COLORS])
    region_set_color.set_value([{"path": [RCN_SET_NAME, name], "color": color} for name, color in RCN_COLORS])
    for view in [protein_features, region_sets, protein_heatmap]:
        view.use_coordination(
            region_obs_type, protein_feature_type, protein_feature_selection, region_color,
            region_set_selection, region_set_color,
        )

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
                    "spatialChannelWindow": window,
                    "spatialChannelVisible": True,
                    "spatialChannelOpacity": 1.0,
                }
                for c, color, window in IMAGE_CHANNELS
            ]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([
            {
                "fileUid": "cells",
                "spatialLayerVisible": True,
                "spatialLayerOpacity": 1.0,
                "segmentationChannel": CL([{
                    "obsType": cell_obs_type,
                    "featureType": cell_feature_type,
                    "featureSelection": cell_feature_selection,
                    "obsColorEncoding": cell_color,
                    "spatialChannelVisible": True,
                    "spatialChannelOpacity": 1.0,
                    "spatialSegmentationFilled": False,
                    "spatialSegmentationStrokeWidth": 1.0,
                }]),
            },
            {
                "fileUid": "lmd_regions",
                "spatialLayerVisible": True,
                "spatialLayerOpacity": 1.0,
                "segmentationChannel": CL([{
                    "obsType": region_obs_type,
                    "featureType": protein_feature_type,
                    "featureSelection": protein_feature_selection,
                    "obsColorEncoding": region_color,
                    "obsSetSelection": region_set_selection,
                    "obsSetColor": region_set_color,
                    "spatialChannelVisible": True,
                    "spatialChannelOpacity": 0.5,
                    "spatialSegmentationFilled": True,
                }]),
            },
            {
                # The manual artefact annotations are hidden initially.
                "fileUid": "artefacts",
                "spatialLayerVisible": False,
                "spatialLayerOpacity": 1.0,
                "segmentationChannel": CL([{
                    "obsType": "artefact",
                    "obsColorEncoding": "cellSetSelection",
                    "spatialChannelVisible": True,
                    "spatialChannelOpacity": 1.0,
                    "spatialSegmentationFilled": False,
                    "spatialSegmentationStrokeWidth": 3.0,
                }]),
            },
        ]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))

    vc.layout(hconcat(
        vconcat(
            spatial,
            hconcat(
                cell_heatmap,
                protein_heatmap,
            ),
            split=[2, 1],
        ),
        vconcat(
            hconcat(
                layer_controller,
                vconcat(
                    cell_features,
                    cell_sets,
                ),
            ),
            hconcat(
                umap,
                vconcat(
                    protein_features,
                    region_sets,
                ),
            ),
        ),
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
