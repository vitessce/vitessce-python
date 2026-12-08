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

from vitessce import (
    VitessceConfig,
    AnnDataWrapper,
    ImageOmeZarrWrapper,
    CoordinationLevel as CL,
    get_initial_coordination_scope_prefix,
    hconcat,
    vconcat,
)

BASE_URL = "{{ base_url }}"
# OME-Zarr outputs are uploaded to GCS.
BASE_URL_GCP = "{{ base_url_gcp }}"
# Spot radius, in the units of obsm/spatial (matches the diamonds drawn by src/create_zarr.py).
SPOT_RADIUS = 10


DESCRIPTION_MD = (
    "This dataset contains spatial gene expression of a fresh frozen human lymph node section, profiled with 10x Genomics Visium."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Human lymph node, 10X Genomics",
        description="Visium Spatial Gene Expression data from 10x Genomics",
    )
    dataset = vc.add_dataset(uid="visium")
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/human_lymph_node_10x_visium.h5ad.zarr",
        obs_feature_matrix_path="X",
        initial_feature_filter_path="var/highly_variable",
        obs_spots_path="obsm/spatial",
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

    spatial_sets = vc.add_view("spatialBeta", dataset=dataset).set_props(title="Spatial (cell sets)")
    spatial_genes = vc.add_view("spatialBeta", dataset=dataset).set_props(title="Spatial (CR2)")
    heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial_sets, spatial_genes, heatmap, layer_controller, obs_sets, feature_list], {
        "obsType": "spot",
    }, meta=False)
    # The two spatial views share zoom and target.
    vc.link_views_by_dict([spatial_sets, spatial_genes], {
        "spatialZoom": -2.598,
        "spatialTargetX": 1008.88,
        "spatialTargetY": 1004.69,
    }, meta=False)
    # Left spatial view: colored by cell set. Right spatial view: colored by gene.
    [set_encoding] = vc.add_coordination("obsColorEncoding")
    set_encoding.set_value("cellSetSelection")
    gene_encoding, gene_selection = vc.add_coordination("obsColorEncoding", "featureSelection")
    gene_encoding.set_value("geneSelection")
    gene_selection.set_value(["CR2"])
    vc.link_views_by_dict([heatmap, obs_sets], {"obsColorEncoding": set_encoding}, meta=False)
    vc.link_views_by_dict([feature_list], {
        "obsColorEncoding": gene_encoding,
        "featureSelection": gene_selection,
    }, meta=False)

    # Both spatial views show the H&E image.
    vc.link_views_by_dict([spatial_sets, spatial_genes, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("visium", "image"))
    # Each spatial view has its own spot layer (with its own color encoding).
    for spatial, spot_scopes in [
        (spatial_sets, {"obsColorEncoding": set_encoding}),
        (spatial_genes, {"obsColorEncoding": gene_encoding, "featureSelection": gene_selection}),
    ]:
        vc.link_views_by_dict([spatial, layer_controller], {
            "spotLayer": CL([{
                "obsType": "spot",
                "spatialSpotRadius": SPOT_RADIUS,
                **spot_scopes,
            }]),
        }, scope_prefix=get_initial_coordination_scope_prefix("visium", "obsSpots"))

    vc.layout(hconcat(
        vconcat(
            spatial_sets,
            hconcat(
                layer_controller,
                obs_sets,
                vconcat(
                    feature_list,
                    description,
                    split=[5, 1],
                ),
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
