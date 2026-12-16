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
SDATA_URL = f"{BASE_URL}/visium_decidua_gsm9080376.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains spatial gene expression of human first-trimester decidua basalis invaded by extravillous trophoblasts, profiled with 10x Genomics Visium. "
    "The data are described in [Moser et al., Human Reproduction 2026](https://doi.org/10.1093/humrep/deag078) "
    "and were obtained from GEO ([GSM9080376](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9080376)). "
    "Leiden clusters were computed in the processing script."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Visium human first-trimester decidua (GSM9080376)",
        description="Moser et al. 2026, with Leiden clusters computed in the processing script",
    )
    wrapper = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/hires_image",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        initial_feature_filter_path="tables/table/var/highly_variable",
        obs_spots_path="shapes/spots",
        obs_set_paths=["tables/table/obs/leiden"],
        obs_set_names=["Leiden"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "spot", "featureType": "gene", "featureValueType": "expression"},
    )
    dataset = vc.add_dataset(name="Visium decidua").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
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
    views = [spatial, layer_controller, feature_list, obs_sets, scatterplot, heatmap]
    vc.link_views_by_dict(views, {"obsType": "spot", "featureType": "gene", "featureValueType": "expression"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            spatial,
            vconcat(layer_controller, feature_list, description, split=[4, 4, 1]),
            vconcat(obs_sets, scatterplot),
            split=[6, 3, 3],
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
