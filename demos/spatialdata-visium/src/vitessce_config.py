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
    "This dataset contains spatial gene expression of adult mouse brain sections, profiled with 10x Genomics Visium. "
    "The data are described in Kleshchevnikov et al., Nature Biotechnology 2022 ([doi.org/10.1038/s41587-021-01139-4](https://doi.org/10.1038/s41587-021-01139-4))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Visium mouse brain",
        description="SpatialData sandbox dataset visium, section ST8059048",
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/visium.spatialdata.zarr",
        image_path="images/ST8059048_hires_image",
        table_path="tables/table",
        # Log-normalized expression of all genes (computed by src/compute_hvg.py).
        obs_feature_matrix_path="tables/table/X",
        # Only load the highly variable genes into the heatmap initially.
        initial_feature_filter_path="tables/table/var/highly_variable",
        obs_spots_path="shapes/ST8059048",
        # The table annotates the spots of two sections (ST8059048 and ST8059050).
        region="ST8059048",
        coordinate_system="ST8059048",
        coordination_values={"obsType": "spot"},
    )
    dataset = vc.add_dataset(name="Visium").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsColorEncoding": "geneSelection",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSpots"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, heatmap], {"obsType": "spot"}, meta=False)
    vc.link_views_by_dict([spatial, layer_controller, feature_list, heatmap], {"featureType": "gene"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            spatial,
            vconcat(
                feature_list,
                layer_controller,
                description,
                split=[3, 2, 2],
            ),
            split=[8, 4],
        ),
        heatmap,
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
