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
    "This dataset contains single-nucleus RNA-seq of archived frozen adult human post-mortem brain tissue, profiled with DroNc-seq. "
    "The data are described in Habib et al., Nature Methods 2017 ([doi.org/10.1038/nmeth.4407](https://doi.org/10.1038/nmeth.4407))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Habib et al., 2017 Nature Methods",
        description="Archived frozen adult human post-mortem brain tissue profiled by snRNA-seq (DroNc-seq)",
    )
    dataset = vc.add_dataset(name="Habib 2017", uid="habib-2017").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/habib_2017_nature_methods.h5ad.zarr",
        obs_feature_matrix_path="X",
        # Only load the highly variable genes into the heatmap initially.
        initial_feature_filter_path="var/highly_variable",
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

    obs_sets = vc.add_view("obsSets", dataset=dataset)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
    heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    feature_list = vc.add_view("featureList", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([obs_sets, obs_set_sizes, scatterplot, heatmap], {"obsType": "cell"}, meta=False)
    vc.link_views_by_dict([scatterplot, heatmap, feature_list], {"featureType": "gene"}, meta=False)
    vc.link_views_by_dict([scatterplot, heatmap], {
        "featureValueType": "expression",
        "featureValueColormapRange": [0.0, 0.35],
    }, meta=False)

    vc.layout(hconcat(
        vconcat(
            hconcat(
                scatterplot,
                obs_sets,
            ),
            heatmap,
        ),
        vconcat(
            obs_set_sizes,
            hconcat(
                feature_list,
                description,
            ),
        ),
        split=[8, 4],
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
