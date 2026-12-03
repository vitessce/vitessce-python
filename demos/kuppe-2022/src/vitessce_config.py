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

# Visium spot radius in the hires image coordinates of obsm/xy_scaled:
# spot_diameter_fullres (76.31) / 2 * tissue_hires_scalef (0.2032), from the Visium scalefactors.
SPOT_RADIUS = 7.75


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.15",
        name="Kuppe et al., 2022 Nature",
        description="Spatial multi-omic map of human myocardial infarction. Visium slide from patient P9, region GT/IZ_P9",
    )
    dataset = vc.add_dataset(name="kuppe_2022_nature", uid="kuppe_2022_nature")
    # Cell sets shared by the snRNA-seq and snATAC-seq cells.
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/kuppe_2022_nature.joint.h5ad.zarr",
        obs_set_paths=["obs/cell_type", "obs/development_stage", "obs/disease", "obs/sex"],
        obs_set_names=["Cell Type", "Development Stage", "Disease", "Sex"],
        coordination_values={"obsType": "cell"},
    ))
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/kuppe_2022_nature.rna.h5ad.zarr",
        obs_feature_matrix_path="X",
        feature_labels_path="var/feature_name",
        obs_embedding_paths=["obsm/X_umap", "obsm/X_pca"],
        obs_embedding_names=["snRNA UMAP", "snRNA PCA"],
        coordination_values={"obsType": "cell", "featureType": "gene", "featureValueType": "transcript count"},
    ))
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/kuppe_2022_nature.atac.h5ad.zarr",
        obs_feature_matrix_path="X",
        feature_labels_path="var/feature_name",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["snATAC UMAP"],
        coordination_values={"obsType": "cell", "featureType": "gene", "featureValueType": "mapped peak count"},
    ))
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/kuppe_2022_nature.visium.h5ad.zarr",
        obs_spots_path="obsm/xy_scaled",
        obs_feature_matrix_path="layers/X_uint8",
        feature_labels_path="var/feature_name",
        obs_set_paths=["obs/cell_type", "obs/development_stage", "obs/disease", "obs/sex"],
        obs_set_names=["Spot Type", "Development Stage", "Disease", "Sex"],
        coordination_values={"obsType": "spot", "featureType": "gene", "featureValueType": "detection count"},
    ))
    dataset.add_object(ImageOmeZarrWrapper(
        img_url=f"{BASE_URL_GCP}/kuppe_2022_nature.visium.ome.zarr",
    ))

    cell_sets = vc.add_view("obsSets", dataset=dataset, uid="A-cell")
    spot_sets = vc.add_view("obsSets", dataset=dataset, uid="A-spot")
    spatial = vc.add_view("spatialBeta", dataset=dataset, uid="B")
    rna_scatterplot = vc.add_view("scatterplot", dataset=dataset, uid="C")
    atac_scatterplot = vc.add_view("scatterplot", dataset=dataset, uid="D")
    feature_list = vc.add_view("featureList", dataset=dataset, uid="E")
    description = vc.add_view("description", dataset=dataset, uid="H")
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset, uid="I")

    vc.link_views([rna_scatterplot], ["embeddingType"], ["snRNA UMAP"])
    vc.link_views([atac_scatterplot], ["embeddingType"], ["snATAC UMAP"])

    # Cells (snRNA-seq and snATAC-seq).
    vc.link_views(
        [cell_sets, rna_scatterplot, atac_scatterplot],
        ["obsType", "obsSetSelection", "obsSetColor"],
        ["cell", None, None],
    )
    vc.link_views([rna_scatterplot, atac_scatterplot], ["embeddingObsSetLabelsVisible"], [True])
    vc.link_views([rna_scatterplot], ["featureValueType", "featureValueColormapRange"], ["transcript count", [0, 0.1]])
    vc.link_views([atac_scatterplot], ["featureValueType", "featureValueColormapRange"], ["mapped peak count", [0, 0.1]])

    # Shared gene selection and color encoding.
    obs_color_encoding, feature_type, feature_selection = vc.add_coordination(
        "obsColorEncoding", "featureType", "featureSelection",
    )
    obs_color_encoding.set_value("cellSetSelection")
    feature_type.set_value("gene")
    feature_selection.set_value(None)
    for view in [cell_sets, spot_sets, rna_scatterplot, atac_scatterplot, feature_list]:
        view.use_coordination(obs_color_encoding)
    for view in [rna_scatterplot, atac_scatterplot, feature_list]:
        view.use_coordination(feature_type, feature_selection)

    # Visium spots: spot sets, the spatial spot layer, and the layer controller.
    spot_obs_type, spot_set_selection, spot_set_color = vc.add_coordination("obsType", "obsSetSelection", "obsSetColor")
    spot_obs_type.set_value("spot")
    spot_set_selection.set_value(None)
    spot_set_color.set_value(None)
    spot_sets.use_coordination(spot_obs_type, spot_set_selection, spot_set_color)
    for view in [spatial, layer_controller]:
        view.use_coordination(spot_obs_type)
    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("kuppe_2022_nature", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsType": spot_obs_type,
            "spatialSpotRadius": SPOT_RADIUS,
            "featureType": feature_type,
            "featureValueType": "detection count",
            "featureSelection": feature_selection,
            "obsColorEncoding": obs_color_encoding,
            "obsSetSelection": spot_set_selection,
            "obsSetColor": spot_set_color,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("kuppe_2022_nature", "obsSpots"))

    vc.layout(vconcat(
        hconcat(
            rna_scatterplot,
            atac_scatterplot,
            spatial,
        ),
        hconcat(
            description,
            vconcat(
                cell_sets,
                spot_sets,
            ),
            feature_list,
            layer_controller,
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
