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


DESCRIPTION_MD = (
    "This dataset contains spatial transcriptomics of a fresh frozen, H&E-stained mouse kidney section, profiled with Illumina StrataMap Spatial Transcriptome."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Illumina StrataMap Spatial (mouse kidney demo)",
        description=(
            "Illumina StrataMap Spatial Transcriptome demo dataset (DRAGEN StrataMap outputs): "
            "registered H&E, 5 um-expanded cell contours, cell-binned counts, Leiden clusters"
        ),
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/stratamap_mouse_kidney.spatialdata.zarr",
        image_path="images/he",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="shapes/cell_boundaries",
        obs_set_paths=["tables/table/obs/leiden"],
        obs_set_names=["Leiden"],
        coordinate_system="global",
        coordination_values={"obsType": "cell"},
    )
    dataset = vc.add_dataset(name="StrataMap").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The cell outlines, feature list, and cell sets share one color encoding.
    [obs_color_encoding] = vc.add_coordination("obsColorEncoding")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([feature_list, obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "segmentationChannel": CL([{
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelOpacity": 0.5,
                "spatialSegmentationFilled": False,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            feature_list,
            obs_sets,
            description,
            split=[3, 3, 5, 1],
        ),
        split=[8, 4],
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
