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
ADATA_URL = f"{BASE_URL}/combat_2022_cell.h5ad.zarr"


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.15",
        name="COMBAT Consortium, 2022 Cell",
        description="COVID-19 Multi-omic Blood Atlas",
    )
    dataset = vc.add_dataset(name="CITE-Seq", uid="a")
    # Gene expression, UMAP, and cell sets.
    dataset.add_object(AnnDataWrapper(
        adata_url=ADATA_URL,
        obs_feature_matrix_path="obsm/X_gene_expression_uint8",
        feature_filter_path="var/is_gene_expression",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        obs_set_paths=["obs/cell_type", "obs/Source"],
        obs_set_names=["Cell Type", "Source"],
        coordination_values={
            "obsType": "cell",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))
    # Antibody capture (surface protein).
    dataset.add_object(AnnDataWrapper(
        adata_url=ADATA_URL,
        obs_feature_matrix_path="obsm/X_antibody_capture_uint8",
        feature_filter_path="var/is_antibody_capture",
        coordination_values={
            "obsType": "cell",
            "featureType": "antibody",
            "featureValueType": "capture",
        },
    ))

    obs_sets = vc.add_view("obsSets", dataset=dataset)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    gene_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    antibody_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset)
    gene_list = vc.add_view("featureList", dataset=dataset)
    antibody_list = vc.add_view("featureList", dataset=dataset)

    # Both scatterplots share the same embedding, camera, and obsType.
    vc.link_views(
        [gene_scatterplot, antibody_scatterplot],
        ["embeddingType", "embeddingZoom", "embeddingTargetX", "embeddingTargetY", "embeddingObsSetLabelsVisible"],
        ["UMAP", None, None, None, True],
    )
    vc.link_views([obs_sets, obs_set_sizes, gene_scatterplot, antibody_scatterplot, gene_list, antibody_list], ["obsType"], ["cell"])
    # One feature type (with its own selection and color encoding) per scatterplot/feature list pair.
    vc.link_views(
        [gene_scatterplot, gene_list],
        ["featureType", "obsColorEncoding", "featureSelection"],
        ["gene", "cellSetSelection", None],
    )
    vc.link_views(
        [antibody_scatterplot, antibody_list],
        ["featureType", "obsColorEncoding", "featureSelection"],
        ["antibody", "cellSetSelection", None],
    )
    vc.link_views([gene_scatterplot], ["featureValueType", "featureValueColormapRange"], ["expression", [0, 0.05]])
    vc.link_views([antibody_scatterplot], ["featureValueType", "featureValueColormapRange"], ["capture", [0, 0.05]])

    vc.layout(hconcat(
        vconcat(
            gene_scatterplot,
            antibody_scatterplot,
        ),
        vconcat(
            gene_list,
            antibody_list,
        ),
        vconcat(
            hconcat(
                obs_sets,
                description,
                split=[3, 2],
            ),
            obs_set_sizes,
        ),
        split=[4, 3, 5],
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
