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

SPATIAL_IMAGE_LAYER = [{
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
}]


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
        obs_locations_path="obsm/xy_scaled",
        obs_segmentations_path="obsm/xy_segmentations_scaled",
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
    spatial = vc.add_view("spatial", dataset=dataset, uid="B")
    rna_scatterplot = vc.add_view("scatterplot", dataset=dataset, uid="C")
    atac_scatterplot = vc.add_view("scatterplot", dataset=dataset, uid="D")
    feature_list = vc.add_view("featureList", dataset=dataset, uid="E")
    description = vc.add_view("description", dataset=dataset, uid="H")
    layer_controller = vc.add_view(
        "layerController", dataset=dataset, uid="I",
    ).set_props(disableChannelsIfRgbDetected=True)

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

    # Visium spots.
    vc.link_views(
        [spot_sets, spatial, layer_controller],
        ["obsType"],
        ["spot"],
    )
    vc.link_views([spot_sets, spatial], ["obsSetSelection", "obsSetColor"], [None, None])
    vc.link_views([spatial], ["featureValueType"], ["detection count"])
    vc.link_views(
        [spatial, layer_controller],
        ["spatialSegmentationLayer", "spatialImageLayer"],
        [{"radius": 65, "stroked": True, "visible": True, "opacity": 1}, SPATIAL_IMAGE_LAYER],
    )

    # Shared gene selection and color encoding.
    vc.link_views(
        [cell_sets, spot_sets, spatial, rna_scatterplot, atac_scatterplot, feature_list],
        ["obsColorEncoding"],
        ["cellSetSelection"],
    )
    vc.link_views(
        [spatial, rna_scatterplot, atac_scatterplot, feature_list],
        ["featureType", "featureSelection"],
        ["gene", None],
    )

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
