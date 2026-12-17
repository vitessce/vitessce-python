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
SDATA_URL = f"{BASE_URL}/visium_human_heart.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains spatial gene expression of an adult human heart section, profiled with 10x Genomics Visium, "
    "with cell2location estimates of cell type abundance per spot. "
    "The data are described in [Kanemaru et al., Nature 2023](https://doi.org/10.1038/s41586-023-06311-1) and were obtained from "
    "[CELLxGENE Discover](https://cellxgene.cziscience.com/collections/3116d060-0a8e-4767-99bb-e866badea1ed)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Visium adult human heart",
        description="Kanemaru et al. 2023 cardiac niches (CELLxGENE), sample HCAHeartST13233999",
    )
    spots = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/fullres_image",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        initial_feature_filter_path="tables/table/var/highly_variable",
        obs_spots_path="shapes/spots",
        obs_set_paths=["tables/table/obs/annotation_final", "tables/table/obs/cell_type"],
        obs_set_names=["Region annotation", "Cell type (Cell Ontology)"],
        coordinate_system="global",
        coordination_values={"obsType": "spot", "featureType": "gene", "featureValueType": "expression"},
    )
    # The cell2location abundances are a second matrix of the same spots, with cell types as features.
    abundance = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/cell_abundance",
        obs_feature_matrix_path="tables/cell_abundance/X",
        coordinate_system="global",
        coordination_values={"obsType": "spot", "featureType": "cellType", "featureValueType": "abundance"},
    )
    dataset = vc.add_dataset(name="Visium human heart").add_object(spots).add_object(abundance)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    abundance_heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsColorEncoding": "cellSetSelection",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSpots"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, abundance_heatmap], {"obsType": "spot"}, meta=False)
    vc.link_views_by_dict([spatial, layer_controller, feature_list], {"featureType": "gene", "featureValueType": "expression"}, meta=False)
    vc.link_views_by_dict([abundance_heatmap], {"featureType": "cellType", "featureValueType": "abundance"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            spatial,
            vconcat(layer_controller, feature_list, description, split=[4, 4, 1]),
            obs_sets,
            split=[6, 3, 3],
        ),
        abundance_heatmap,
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
