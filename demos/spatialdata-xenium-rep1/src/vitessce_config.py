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
SDATA_URL = f"{BASE_URL}/xenium_rep1_io.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains in situ gene expression of an FFPE human breast cancer section, profiled with 10x Genomics Xenium In Situ. "
    "The data are described in Janesick et al., Nature Communications 2023 ([doi.org/10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Xenium human breast cancer (replicate 1)",
        description="SpatialData sandbox dataset xenium_rep1_io, with morton-sorted transcripts",
    )
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/morphology_focus",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="shapes/cell_boundaries",
        coordinate_system="global",
        coordination_values={"obsType": "cell"},
    )
    points = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_points_path="points/transcripts_with_morton_codes",
        coordinate_system="global",
        coordination_values={"obsType": "point", "featureType": "gene"},
    )
    dataset = vc.add_dataset(name="Xenium").add_object(cells).add_object(points)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True, requireShiftForMultiSelect=False)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "segmentationChannel": CL([{
                "obsType": "cell",
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "pointLayer": CL([{
            "obsType": "point",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsPoints"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            feature_list,
            layer_controller,
            obs_sets,
            description,
            split=[3, 3, 4, 2],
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
