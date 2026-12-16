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

from vitessce import VitessceConfig, AnnDataWrapper, hconcat, vconcat

BASE_URL = "{{ base_url }}"


DESCRIPTION_MD = (
    "This dataset contains single-cell RNA-seq of T, NK and innate lymphoid cells from human fetal lung, profiled with 10x Genomics Chromium Single Cell 5' (v1). "
    "The data are described in [He et al., Cell 2022](https://doi.org/10.1016/j.cell.2022.11.005) and were obtained from [CELLxGENE Discover](https://cellxgene.cziscience.com/collections/2d2e2acd-dade-489f-a2da-6c11aa654028)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="10x Chromium human fetal lung T, NK and ILC cells",
        description="He et al. 2022 fetal lung atlas (CELLxGENE), with the authors' cell type annotations and UMAP",
    )
    dataset = vc.add_dataset(name="Fetal lung T, NK and ILC cells").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/chromium_fetal_lung_t_nk_ilc.h5ad.zarr",
        obs_feature_matrix_path="X",
        # Only load the cell type marker genes into the heatmap initially.
        initial_feature_filter_path="var/is_marker",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        obs_set_paths=["obs/new_celltype", "obs/cell_type", "obs/leiden", "obs/dissection", "obs/phase"],
        obs_set_names=["Cell type (authors)", "Cell type (Cell Ontology)", "Leiden", "Dissection", "Cell cycle phase"],
        coordination_values={
            "obsType": "cell",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))

    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    violin = vc.add_view("obsSetFeatureValueDistribution", dataset=dataset)
    heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    dot_plot = vc.add_view("dotPlot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([scatterplot, obs_sets, obs_set_sizes, violin, heatmap, dot_plot], {"obsType": "cell"}, meta=False)
    vc.link_views_by_dict([scatterplot, feature_list, violin, heatmap, dot_plot], {"featureType": "gene"}, meta=False)
    vc.link_views_by_dict([scatterplot, violin, heatmap, dot_plot], {"featureValueType": "expression"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            scatterplot,
            vconcat(obs_sets, feature_list, split=[4, 3]),
            vconcat(dot_plot, violin, split=[4, 3]),
            split=[5, 3, 4],
        ),
        hconcat(
            heatmap,
            vconcat(obs_set_sizes, description, split=[4, 1]),
            split=[8, 4],
        ),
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
