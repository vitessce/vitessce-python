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
    "This dataset contains single-cell RNA-seq of human peripheral blood mononuclear cells (PBMCs), profiled with Parse Biosciences Evercode Whole Transcriptome (split-pool combinatorial barcoding). "
    "The data are described in [Tran et al., bioRxiv 2022](https://doi.org/10.1101/2022.08.27.505512)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Parse Biosciences Evercode WT PBMCs",
        description=(
            "Parse Biosciences Evercode Whole Transcriptome (WT v1, split-pool combinatorial barcoding) "
            "of ~10k PBMCs from four healthy donors. "
            "Processed with Scanpy (QC, normalization, HVG, PCA, UMAP, Leiden clustering, marker genes)."
        ),
    )
    dataset = vc.add_dataset(name="Parse PBMC", uid="parse-pbmc").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/parse_pbmc_wt_v1.h5ad.zarr",
        obs_feature_matrix_path="X",
        # Only load the highly variable and marker genes into the heatmap initially.
        initial_feature_filter_path="var/is_heatmap_gene",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        obs_set_paths=["obs/leiden", "obs/sample"],
        obs_set_names=["Leiden Cluster", "Donor"],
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
    treemap = vc.add_view("treemap", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([scatterplot, obs_sets, obs_set_sizes, violin, heatmap, treemap], {
        "obsType": "cell",
    }, meta=False)
    vc.link_views_by_dict([scatterplot, feature_list, violin, heatmap], {"featureType": "gene"}, meta=False)
    vc.link_views_by_dict([scatterplot, violin, heatmap], {"featureValueType": "expression"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            scatterplot,
            vconcat(
                obs_sets,
                feature_list,
                split=[4, 3],
            ),
            vconcat(
                obs_set_sizes,
                violin,
                split=[4, 3],
            ),
            split=[5, 3, 4],
        ),
        hconcat(
            heatmap,
            vconcat(
                treemap,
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
