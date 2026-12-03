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
        name="Habib et al., 2017 Nature Methods",
        description="Archived frozen adult human post-mortem brain tissue profiled by snRNA-seq (DroNc-seq)",
    )
    dataset = vc.add_dataset(name="Habib 2017", uid="habib-2017").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/habib_2017_nature_methods.h5ad.zarr",
        obs_feature_matrix_path="layers/X_uint8",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        obs_set_paths=["obs/CellType"],
        obs_set_names=["Cell Type"],
        coordination_values={
            "obsType": "cell",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))

    obs_sets = vc.add_view("obsSets", dataset=dataset, x=4, y=0, w=4, h=4)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset, x=8, y=0, w=4, h=4)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP", x=0, y=0, w=4, h=4)
    heatmap = vc.add_view("heatmap", dataset=dataset, x=0, y=4, w=8, h=4).set_props(transpose=True)
    feature_list = vc.add_view("featureList", dataset=dataset, x=8, y=4, w=2, h=4)
    vc.add_view("description", dataset=dataset, x=10, y=4, w=2, h=4)

    vc.link_views([obs_sets, obs_set_sizes, scatterplot, heatmap], ["obsType"], ["cell"])
    vc.link_views([scatterplot, heatmap, feature_list], ["featureType"], ["gene"])
    vc.link_views([scatterplot, heatmap], ["featureValueType", "featureValueColormapRange"], ["expression", [0.0, 0.35]])
    return vc


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", type=str, required=True, help="Output vitessce.template.json")
    args = parser.parse_args()
    config = create_config().to_dict()
    with open(args.output, "w") as f:
        json.dump(config, f, indent=2)
        f.write("\n")
