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

from vitessce import VitessceConfig, AnnDataWrapper, ImageOmeZarrWrapper, hconcat, vconcat

BASE_URL = "{{ base_url }}"
# OME-Zarr outputs are uploaded to GCS.
BASE_URL_GCP = "{{ base_url_gcp }}"


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.15",
        name="Human lymph node, 10X Genomics",
        description="Visium Spatial Gene Expression data from 10x Genomics",
    )
    dataset = vc.add_dataset(uid="visium")
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/human_lymph_node_10x_visium.h5ad.zarr",
        obs_feature_matrix_path="X",
        initial_feature_filter_path="var/highly_variable",
        obs_locations_path="obsm/spatial",
        obs_segmentations_path="obsm/segmentations",
        obs_embedding_paths=["obsm/X_umap", "obsm/X_pca"],
        obs_embedding_names=["UMAP", "PCA"],
        obs_set_paths=["obs/clusters"],
        obs_set_names=["Leiden Cluster"],
        coordination_values={
            "obsType": "spot",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))
    dataset.add_object(ImageOmeZarrWrapper(
        img_url=f"{BASE_URL_GCP}/human_lymph_node_10x_visium.ome.zarr",
    ))

    spatial_sets = vc.add_view("spatial", dataset=dataset)
    spatial_genes = vc.add_view("spatial", dataset=dataset)
    heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    layer_controller = vc.add_view("layerController", dataset=dataset).set_props(disableChannelsIfRgbDetected=True)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)

    vc.link_views([spatial_sets, spatial_genes, heatmap, layer_controller, obs_sets, feature_list], ["obsType"], ["spot"])
    vc.link_views(
        [spatial_sets, spatial_genes, layer_controller],
        ["spatialImageLayer", "spatialSegmentationLayer"],
        [
            [{
                "type": "raster",
                "index": 0,
                "colormap": None,
                "transparentColor": None,
                "opacity": 1,
                "domainType": "Min/Max",
                "channels": [
                    {"selection": {"c": 0}, "color": [255, 0, 0], "visible": True, "slider": [0, 255]},
                    {"selection": {"c": 1}, "color": [0, 255, 0], "visible": True, "slider": [0, 255]},
                    {"selection": {"c": 2}, "color": [0, 0, 255], "visible": True, "slider": [0, 255]},
                ],
            }],
            {"radius": 65, "stroked": True, "visible": True, "opacity": 1},
        ],
    )
    vc.link_views(
        [spatial_sets, spatial_genes],
        ["spatialZoom", "spatialTargetX", "spatialTargetY"],
        [-2.598, 1008.88, 1004.69],
    )
    # Left spatial view: colored by cell set. Right spatial view: colored by gene.
    vc.link_views([spatial_sets, heatmap, obs_sets], ["obsColorEncoding"], ["cellSetSelection"])
    vc.link_views([spatial_genes, feature_list], ["obsColorEncoding", "featureSelection"], ["geneSelection", ["CR2"]])

    vc.layout(hconcat(
        vconcat(
            spatial_sets,
            hconcat(
                layer_controller,
                obs_sets,
                feature_list,
            ),
        ),
        vconcat(
            spatial_genes,
            heatmap,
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
