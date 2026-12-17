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
    "This dataset contains MERFISH spatial transcriptomics (500-gene panel) of one coronal section (C57BL6J-638850.38) "
    "of an adult mouse brain, with cell type labels from the Allen whole mouse brain taxonomy and Allen CCF regions, "
    "from the Allen Brain Cell Atlas. The data are described in [Yao et al., Nature 2023](https://doi.org/10.1038/s41586-023-06812-z). "
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="MERFISH mouse brain coronal section (Allen ABC atlas, C57BL6J-638850.38)",
        description="Allen MERFISH (Yao et al. 2023), one coronal section, with ABC atlas cell types, CCF regions, and an expression UMAP",
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/allen_merfish_section_38.spatialdata.zarr",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        # The source data has no segmentations, so each cell is a circle.
        obs_spots_path="shapes/cell_circles",
        obs_set_paths=[
            "tables/table/obs/cell_group",
            "tables/table/obs/class",
            "tables/table/obs/subclass",
            "tables/table/obs/supertype",
            "tables/table/obs/cluster",
            "tables/table/obs/neurotransmitter",
            "tables/table/obs/ccf_region",
        ],
        obs_set_names=["Cell group", "Class", "Subclass", "Supertype", "Cluster", "Neurotransmitter", "CCF region"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell"},
    )
    dataset = vc.add_dataset(name="C57BL6J-638850.38").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The cell spot layer, cell sets, feature list, and UMAP share one color encoding
    # (and feature selection), so selecting a set or a gene recolors the cells in both plots.
    obs_color_encoding, feature_selection = vc.add_coordination("obsColorEncoding", "featureSelection")
    obs_color_encoding.set_value("cellSetSelection")
    feature_selection.set_value(None)
    vc.link_views_by_dict([obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)
    vc.link_views_by_dict([feature_list, scatterplot], {
        "obsColorEncoding": obs_color_encoding,
        "featureSelection": feature_selection,
    }, meta=False)
    vc.link_views_by_dict([scatterplot], {"embeddingType": "UMAP"}, meta=False)
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsType": "cell",
            "obsColorEncoding": obs_color_encoding,
            "featureSelection": feature_selection,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSpots"))
    vc.link_views_by_dict([spatial, layer_controller, obs_sets, feature_list, scatterplot], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            feature_list,
            description,
            split=[4, 6, 2],
        ),
        vconcat(
            obs_sets,
            scatterplot,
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
