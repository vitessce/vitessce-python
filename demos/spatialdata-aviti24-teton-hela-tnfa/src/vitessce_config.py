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
    "This dataset contains targeted transcript counts and cell paint morphology of human HeLa cells (a cell line) stimulated with TNF-alpha over a time course, profiled with Element Biosciences AVITI24 Teton CytoProfiling. "
    "The data are described in Lopez et al., bioRxiv 2025 ([doi.org/10.1101/2025.05.03.651997](https://doi.org/10.1101/2025.05.03.651997))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="AVITI24 Teton CytoProfiling of TNF-alpha-stimulated HeLa cells",
        description=(
            "Element Biosciences AVITI24 RawCellStats from Zenodo 10.5281/zenodo.17394327 (Lopez et al.). "
            "Cells are circles at their centroids, with tiles laid out on the flow cell grid."
        ),
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/aviti24_teton_hela_tnfa.spatialdata.zarr",
        table_path="tables/counts",
        obs_feature_matrix_path="tables/counts/X",
        obs_spots_path="shapes/cells",
        obs_set_paths=[
            "tables/counts/obs/leiden",
            "tables/counts/obs/treatment",
            "tables/counts/obs/time_min",
            "tables/counts/obs/well_label",
        ],
        obs_set_names=["Leiden clusters", "Treatment", "Time (minutes)", "Well label"],
        obs_embedding_paths=["tables/counts/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "featureType": "target"},
    )
    dataset = vc.add_dataset(name="AVITI24 Teton").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    obs_type, feature_type, obs_color_encoding = vc.add_coordination("obsType", "featureType", "obsColorEncoding")
    obs_type.set_value("cell")
    feature_type.set_value("target")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([scatterplot], {"embeddingType": "UMAP"}, meta=False)

    # The spot layer shares obsType, featureType, and color encoding with the other views.
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsType": obs_type,
            "featureType": feature_type,
            "obsColorEncoding": obs_color_encoding,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSpots"))
    vc.link_views_by_dict([spatial, layer_controller], {"obsType": obs_type, "featureType": feature_type}, meta=False)
    vc.link_views_by_dict([feature_list, obs_sets, scatterplot], {
        "obsType": obs_type,
        "featureType": feature_type,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            obs_sets,
            split=[4, 8],
        ),
        vconcat(
            feature_list,
            scatterplot,
            description,
            split=[4, 6, 2],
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
