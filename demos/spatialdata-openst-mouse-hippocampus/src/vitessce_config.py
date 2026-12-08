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

NAME = "Open-ST adult mouse hippocampus (Schott et al. 2024)"
DESCRIPTION = (
    "Open-ST spatial transcriptomics of an adult mouse hippocampus section: H&E image, "
    "image-based cell segmentation, and cell-by-gene counts, with Leiden clusters and UMAP"
)


DESCRIPTION_MD = (
    "This dataset contains spatial transcriptomics of an adult mouse hippocampus section, profiled with Open-ST from the Rajewsky lab (MDC Berlin). "
    "The data are described in Schott et al., Cell 2024 ([doi.org/10.1016/j.cell.2024.05.055](https://doi.org/10.1016/j.cell.2024.05.055))."
)


def create_config():
    vc = VitessceConfig(schema_version="1.0.18", name=NAME, description=DESCRIPTION)
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/openst_mouse_hippocampus.spatialdata.zarr",
        image_path="images/image",
        table_path="tables/table",
        region="cell_labels",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="labels/cell_labels",
        obs_set_paths=["tables/table/obs/leiden"],
        obs_set_names=["Leiden"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "featureType": "gene", "fileUid": "cells"},
    )
    dataset = vc.add_dataset(name=NAME).add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    umap = vc.add_view("scatterplot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([umap], {"embeddingType": "UMAP"}, meta=False)
    # The segmentations, gene list, cell sets, and UMAP share the gene selection and color encoding.
    feature_selection, obs_color_encoding = vc.add_coordination("featureSelection", "obsColorEncoding")
    feature_selection.set_value(None)
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([feature_list, obs_sets, umap], {
        "featureSelection": feature_selection,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "fileUid": "cells",
            "photometricInterpretation": "RGB",
            "spatialLayerOpacity": 1.0,
            "spatialLayerVisible": True,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "fileUid": "cells",
            "spatialLayerVisible": True,
            "spatialLayerOpacity": 1.0,
            "segmentationChannel": CL([{
                "obsType": "cell",
                "featureType": "gene",
                "featureSelection": feature_selection,
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelVisible": True,
                "spatialChannelOpacity": 0.7,
                "spatialSegmentationFilled": True,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, umap], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            umap,
        ),
        vconcat(
            feature_list,
            obs_sets,
            description,
            split=[5, 5, 2],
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
