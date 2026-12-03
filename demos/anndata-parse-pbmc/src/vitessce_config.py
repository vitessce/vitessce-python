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

from vitessce import VitessceConfig, AnnDataWrapper

BASE_URL = "{{ base_url }}"


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.15",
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

    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP", x=0, y=0, w=5, h=6)
    obs_sets = vc.add_view("obsSets", dataset=dataset, x=5, y=0, w=3, h=3)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset, x=8, y=0, w=4, h=3)
    feature_list = vc.add_view("featureList", dataset=dataset, x=5, y=3, w=3, h=3)
    violin = vc.add_view("obsSetFeatureValueDistribution", dataset=dataset, x=8, y=3, w=4, h=3)
    heatmap = vc.add_view("heatmap", dataset=dataset, x=0, y=6, w=9, h=4).set_props(transpose=True)
    vc.add_view("description", dataset=dataset, x=9, y=6, w=3, h=4)

    vc.link_views([scatterplot, obs_sets, obs_set_sizes, violin, heatmap], ["obsType"], ["cell"])
    vc.link_views([scatterplot, feature_list, violin, heatmap], ["featureType"], ["gene"])
    vc.link_views([scatterplot, violin, heatmap], ["featureValueType"], ["expression"])
    return vc


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", type=str, required=True, help="Output vitessce.template.json")
    args = parser.parse_args()
    config = create_config().to_dict()
    with open(args.output, "w") as f:
        json.dump(config, f, indent=2)
        f.write("\n")
