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
    "This dataset contains spatial gene expression of an FFPE mouse small intestine section, profiled with 10x Genomics Visium HD."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Visium HD (Space Ranger 3.0.0) mouse small intestine",
        description="SpatialData sandbox dataset visium_hd_3.0.0_io, with bins rasterized to Labels elements",
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/visium_hd_3.0.0_io.spatialdata.zarr",
        image_path="images/Visium_HD_Mouse_Small_Intestine_full_image",
        table_path="tables/square_016um",
        obs_feature_matrix_path="tables/square_016um/X",
        # 16um bins, rasterized to a Labels element by src/rasterize_bins.py.
        obs_segmentations_path="labels/rasterized_016um",
        coordinate_system="Visium_HD_Mouse_Small_Intestine",
        coordination_values={"obsType": "bin"},
    )
    dataset = vc.add_dataset(name="Visium HD").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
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
                "featureValueColormapRange": [0, 0.5],
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets], {
        "obsType": "bin",
        "featureSelection": ["AA986860"],
    }, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            feature_list,
            layer_controller,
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
