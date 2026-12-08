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

NAME = "CODEX human large intestine (HuBMAP HBM996.CGFD.228)"
DESCRIPTION = (
    "Akoya CODEX 54-channel image of human large intestine (Hickey et al. 2023) "
    "with Cytokit segmentation and SPRM cell-by-marker table, from HuBMAP"
)
SDATA_URL = f"{BASE_URL}/codex_hubmap_large_intestine.spatialdata.zarr"
# Initially-visible image channels: (channel index, color, contrast window).
IMAGE_CHANNELS = [
    (0, [0, 0, 255], [0, 8000]),
    (50, [0, 255, 0], [0, 4000]),
    (7, [255, 0, 0], [0, 6000]),
    (46, [255, 255, 0], [0, 1500]),
    (25, [255, 0, 255], [0, 8000]),
]


DESCRIPTION_MD = (
    "This dataset contains multiplexed immunofluorescence imaging of human large intestine, profiled with Akoya Biosciences CODEX (PhenoCycler) by the HuBMAP Stanford TMC. "
    "The data are described in [Hickey et al., Nature 2023](https://doi.org/10.1038/s41586-023-05915-x). "
    "HuBMAP is described in [HuBMAP Consortium, Nature 2019](https://doi.org/10.1038/s41586-019-1629-x) and [Turner et al., Nature Communications 2026](https://doi.org/10.1038/s41467-026-77835-z)."
)


def create_config():
    vc = VitessceConfig(schema_version="1.0.18", name=NAME, description=DESCRIPTION)
    wrapper = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/image",
        table_path="tables/table",
        region="cell_labels",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="labels/cell_labels",
        obs_set_paths=[
            "tables/table/obs/leiden",
            "tables/table/obs/k_means_mean_expression",
            "tables/table/obs/k_means_covariance_expression",
            "tables/table/obs/k_means_total_expression",
            "tables/table/obs/k_means_umap_all_features",
        ],
        obs_set_names=[
            "Leiden",
            "SPRM K-Means [Mean] Expression",
            "SPRM K-Means [Covariance] Expression",
            "SPRM K-Means [Total] Expression",
            "SPRM K-Means [UMAP All Features]",
        ],
        # UMAP computed from the marker intensities by src/sprm_to_spatialdata.py.
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "featureType": "marker"},
    )
    dataset = vc.add_dataset(name=NAME).add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset)
    heatmap = vc.add_view("heatmap", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([scatterplot], {"embeddingType": "UMAP"}, meta=False)
    # The segmentations, feature list, cell sets, UMAP, and heatmap share the feature type
    # (the table's features are markers, not genes), feature selection, and color encoding.
    feature_type, feature_selection, obs_color_encoding = vc.add_coordination(
        "featureType", "featureSelection", "obsColorEncoding",
    )
    feature_type.set_value("marker")
    feature_selection.set_value(None)
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([spatial, layer_controller], {"featureType": feature_type}, meta=False)
    vc.link_views_by_dict([feature_list, obs_sets, scatterplot, heatmap], {
        "featureType": feature_type,
        "featureSelection": feature_selection,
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
                    "spatialChannelWindow": window,
                    "spatialChannelVisible": True,
                }
                for c, color, window in IMAGE_CHANNELS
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
                "featureSelection": feature_selection,
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelVisible": True,
                "spatialSegmentationFilled": False,
                "spatialSegmentationStrokeWidth": 1.0,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, scatterplot, heatmap], {
        "obsType": "cell",
    }, meta=False)

    vc.layout(hconcat(
        vconcat(
            spatial,
            heatmap,
        ),
        vconcat(
            hconcat(
                vconcat(
                    layer_controller,
                    description,
                    split=[5, 1],
                ),
                vconcat(
                    feature_list,
                    obs_sets,
                ),
            ),
            scatterplot,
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
