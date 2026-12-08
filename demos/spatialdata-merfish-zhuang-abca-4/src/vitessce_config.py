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
    "This dataset contains spatial transcriptomics (1,122-gene panel) of sagittal sections of an adult mouse brain, profiled with MERFISH by the Zhuang lab. "
    "The data are described in Zhang et al., Nature 2023 ([doi.org/10.1038/s41586-023-06808-9](https://doi.org/10.1038/s41586-023-06808-9))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="MERFISH whole mouse brain (Zhuang-ABCA-4)",
        description=(
            "Zhuang lab MERFISH (Zhang et al. 2023), three sagittal sections laid out side by side, "
            "with ABC atlas cell type labels"
        ),
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/zhuang_abca_4.spatialdata.zarr",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        # The source data has no segmentations, so each cell is a circle.
        obs_spots_path="shapes/cell_circles",
        obs_set_paths=[
            "tables/table/obs/class",
            "tables/table/obs/subclass",
            "tables/table/obs/supertype",
            "tables/table/obs/neurotransmitter",
            "tables/table/obs/brain_section_label",
        ],
        obs_set_names=["Class", "Subclass", "Supertype", "Neurotransmitter", "Brain section"],
        coordinate_system="global",
        coordination_values={"obsType": "cell"},
    )
    dataset = vc.add_dataset(name="Zhuang-ABCA-4").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The cell spot layer, cell sets, and feature list share one color encoding
    # (and feature selection), so selecting a set or a gene recolors the cells.
    obs_color_encoding, feature_selection = vc.add_coordination("obsColorEncoding", "featureSelection")
    obs_color_encoding.set_value("cellSetSelection")
    feature_selection.set_value(None)
    vc.link_views_by_dict([obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)
    vc.link_views_by_dict([feature_list], {
        "obsColorEncoding": obs_color_encoding,
        "featureSelection": feature_selection,
    }, meta=False)
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsType": "cell",
            "obsColorEncoding": obs_color_encoding,
            "featureSelection": feature_selection,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSpots"))
    vc.link_views_by_dict([spatial, layer_controller, obs_sets, feature_list], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            obs_sets,
            feature_list,
            description,
            split=[3, 4, 3, 2],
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
