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
        name="Meta-analysis, Azimuth 2022",
        description="Meta-analysis of 10 datasets of healthy and diseased human lung",
    )
    dataset = vc.add_dataset(name="azimuth_2022_meta", uid="azimuth_2022_meta").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/meta_2022_azimuth.h5ad.zarr",
        obs_feature_matrix_path="X",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        feature_labels_path="var/feature_name",
        obs_set_paths=[
            "obs/cell_type",
            ["obs/annotation.l2", "obs/annotation.l1"],
            "obs/assay",
            "obs/disease",
            "obs/organism",
            "obs/sex",
            "obs/tissue",
            "obs/self_reported_ethnicity",
            "obs/development_stage",
        ],
        obs_set_names=[
            "Cell Type",
            "Cell Type Annotation",
            "Assay",
            "Disease",
            "Organism",
            "Sex",
            "Tissue",
            "Ethnicity",
            "Development Stage",
        ],
        coordination_values={
            "obsType": "cell",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))

    obs_sets = vc.add_view("obsSets", dataset=dataset, x=10, y=6, w=2, h=6)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset, x=8, y=1, w=4, h=5)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP", x=0, y=0, w=8, h=12)
    feature_list = vc.add_view("featureList", dataset=dataset, x=8, y=6, w=2, h=6)
    vc.add_view("description", dataset=dataset, x=8, y=0, w=4, h=1)

    vc.link_views([obs_sets, obs_set_sizes, scatterplot], ["obsType"], ["cell"])
    vc.link_views([scatterplot, feature_list], ["featureType"], ["gene"])
    vc.link_views([scatterplot], ["featureValueType"], ["expression"])
    return vc


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", type=str, required=True, help="Output vitessce.template.json")
    args = parser.parse_args()
    config = create_config().to_dict()
    with open(args.output, "w") as f:
        json.dump(config, f, indent=2)
        f.write("\n")
