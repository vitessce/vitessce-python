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
    "This dataset contains single-cell RNA-seq of human peripheral blood mononuclear cells (PBMCs) from a healthy donor, profiled with 10x Genomics Chromium Single Cell 3' (v3.1)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="10x Chromium PBMCs from a Healthy Donor",
        description=(
            "10x Genomics Chromium single-cell gene expression (3' v3.1) of ~10k PBMCs from a healthy donor. "
            "Processed with Scanpy (QC, normalization, HVG, PCA, UMAP, Leiden clustering, marker genes)."
        ),
    )
    dataset = vc.add_dataset(name="Chromium PBMC", uid="chromium-pbmc").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/chromium_pbmc_healthy_donor.h5ad.zarr",
        obs_feature_matrix_path="X",
        # Only load the highly variable and marker genes into the heatmap initially.
        initial_feature_filter_path="var/is_heatmap_gene",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        obs_set_paths=["obs/leiden"],
        obs_set_names=["Leiden Cluster"],
        coordination_values={
            "obsType": "cell",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))

    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True)
    violin = vc.add_view("obsSetFeatureValueDistribution", dataset=dataset)
    heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    dot_plot = vc.add_view("dotPlot", dataset=dataset)
    histogram = vc.add_view("featureValueHistogram", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([scatterplot, obs_sets, violin, heatmap, dot_plot, histogram], {
        "obsType": "cell",
    }, meta=False)
    vc.link_views_by_dict([scatterplot, feature_list, violin, heatmap, dot_plot, histogram], {
        "featureType": "gene",
    }, meta=False)
    vc.link_views_by_dict([scatterplot, violin, heatmap, dot_plot, histogram], {
        "featureValueType": "expression",
    }, meta=False)

    vc.layout(vconcat(
        hconcat(
            scatterplot,
            vconcat(
                obs_sets,
                feature_list,
                split=[4, 3],
            ),
            vconcat(
                dot_plot,
                violin,
                split=[4, 3],
            ),
            split=[5, 3, 4],
        ),
        hconcat(
            heatmap,
            vconcat(
                histogram,
                description,
                split=[4, 1],
            ),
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
