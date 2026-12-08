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
    "This dataset contains spatial gene expression of a fresh frozen mouse brain section, profiled with 10x Genomics Visium HD 3'."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Visium HD (Space Ranger 4.0.1) 3' mouse brain",
        description="SpatialData sandbox dataset visium_hd_4.0.1_io, with cell segmentations",
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/visium_hd_4.0.1_io.spatialdata.zarr",
        image_path="images/Visium_HD_3prime_Mouse_Brain_hires_image",
        table_path="tables/cell_segmentations",
        obs_feature_matrix_path="tables/cell_segmentations/X",
        obs_segmentations_path="shapes/Visium_HD_3prime_Mouse_Brain_cell_segmentations",
        coordinate_system="Visium_HD_3prime_Mouse_Brain",
        coordination_values={"obsType": "cell"},
    )
    dataset = vc.add_dataset(name="Visium HD").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "segmentationChannel": CL([{
                "spatialChannelOpacity": 0.5,
                "obsColorEncoding": "geneSelection",
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            feature_list,
            layer_controller,
            description,
            split=[6, 5, 1],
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
