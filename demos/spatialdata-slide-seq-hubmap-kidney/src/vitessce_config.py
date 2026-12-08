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
    "This dataset contains spatial transcriptomics of human kidney cortex, profiled with Slide-seqV2 by the HuBMAP Broad Institute RTI. "
    "The method is described in [Stickels et al., Nature Biotechnology 2021](https://doi.org/10.1038/s41587-020-0739-1). "
    "HuBMAP is described in [HuBMAP Consortium, Nature 2019](https://doi.org/10.1038/s41586-019-1629-x) and [Turner et al., Nature Communications 2026](https://doi.org/10.1038/s41467-026-77835-z)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Slide-seq human kidney (HuBMAP HBM537.GVTL.683)",
        description=(
            "Slide-seqV2 beads from HuBMAP dataset HBM537.GVTL.683, with Leiden clusters, UMAP, "
            "and Azimuth cell type predictions from the HuBMAP Salmon pipeline"
        ),
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/hubmap_slide_seq_kidney.spatialdata.zarr",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_spots_path="shapes/beads",
        obs_set_paths=["tables/table/obs/leiden", "tables/table/obs/predicted_ASCT_celltype"],
        obs_set_names=["Leiden", "Predicted cell type (Azimuth)"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "bead"},
    )
    dataset = vc.add_dataset(name="Slide-seq").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The spot layer, feature list, cell sets, and UMAP share one color encoding.
    [obs_color_encoding] = vc.add_coordination("obsColorEncoding")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsColorEncoding": obs_color_encoding,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSpots"))
    vc.link_views_by_dict([feature_list, obs_sets, scatterplot], {"obsColorEncoding": obs_color_encoding}, meta=False)
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, scatterplot], {
        "obsType": "bead",
    }, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            scatterplot,
        ),
        vconcat(
            feature_list,
            obs_sets,
            description,
            split=[6, 5, 1],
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
