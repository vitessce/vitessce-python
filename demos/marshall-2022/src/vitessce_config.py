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


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.15",
        name="Marshall et al., 2022 iScience",
        description="Spatial transcriptomics (Slide-seqV2) in the healthy human kidney (Puck_200903_13)",
    )
    dataset = vc.add_dataset(name="marshall_2022", uid="marshall_2022").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/marshall_2022_iscience.h5ad.zarr",
        obs_feature_matrix_path="X",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        obs_locations_path="obsm/X_spatial",
        obs_segmentations_path="obsm/X_segmentations",
        obs_set_paths=["obs/cell_type"],
        obs_set_names=["Bead Type"],
        feature_labels_path="var/feature_name",
        coordination_values={
            "obsType": "bead",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))

    obs_sets = vc.add_view("obsSets", dataset=dataset)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
    spatial = vc.add_view("spatial", dataset=dataset)
    layer_controller = vc.add_view("layerController", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    description = vc.add_view("description", dataset=dataset)

    vc.link_views([obs_sets, obs_set_sizes, scatterplot, spatial, layer_controller, feature_list], ["obsType"], ["bead"])
    vc.link_views([scatterplot, spatial, layer_controller, feature_list], ["featureType"], ["gene"])
    vc.link_views([scatterplot, spatial, layer_controller], ["featureValueType"], ["expression"])
    vc.link_views([scatterplot, spatial], ["featureValueColormapRange"], [[0.0, 0.1]])
    vc.link_views(
        [spatial, layer_controller],
        ["spatialSegmentationLayer"],
        [{"opacity": 1, "radius": 50, "visible": True, "stroked": False}],
    )

    vc.layout(hconcat(
        vconcat(
            scatterplot,
            spatial,
        ),
        vconcat(
            obs_sets,
            layer_controller,
        ),
        vconcat(
            obs_set_sizes,
            hconcat(
                feature_list,
                description,
            ),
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
