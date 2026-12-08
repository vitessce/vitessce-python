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
    SpatialDataWrapper,
    CoordinationLevel as CL,
    hconcat,
    vconcat,
)

BASE_URL = "{{ base_url }}"
SDATA_URL = f"{BASE_URL}/dbit_seq_mouse_embryo_e10.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains spatial co-profiling of the transcriptome and 22 proteins in an embryonic day 10 (E10) mouse embryo section, using DBiT-seq (deterministic barcoding in tissue). "
    "The data are described in Liu et al., Cell 2020 ([doi.org/10.1016/j.cell.2020.10.026](https://doi.org/10.1016/j.cell.2020.10.026))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="DBiT-seq E10 mouse embryo (Liu et al. 2020)",
        description="DBiT-seq 50 um pixels with co-profiled mRNA and protein (GEO GSE137986, samples GSM4189613 and GSM4202307)",
    )
    # Both tables annotate the same `pixels` shapes element.
    rna = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/tissue_image",
        table_path="tables/rna",
        region="pixels",
        obs_feature_matrix_path="tables/rna/X",
        obs_segmentations_path="shapes/pixels",
        obs_set_paths=["tables/rna/obs/leiden"],
        obs_set_names=["Leiden (RNA)"],
        obs_embedding_paths=["tables/rna/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "pixel", "featureType": "gene", "featureValueType": "expression"},
    )
    protein = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/protein",
        region="pixels",
        obs_feature_matrix_path="tables/protein/X",
        coordination_values={"obsType": "pixel", "featureType": "protein", "featureValueType": "expression"},
    )
    dataset = vc.add_dataset(name="DBiT-seq E10 mouse embryo (Liu et al. 2020)").add_object(rna).add_object(protein)

    rna_spatial = vc.add_view("spatialBeta", dataset=dataset).set_props(title="Spatial (mRNA)")
    rna_layers = vc.add_view("layerControllerBeta", dataset=dataset).set_props(title="Layers (mRNA)")
    rna_features = vc.add_view("featureList", dataset=dataset).set_props(title="mRNA features")
    protein_spatial = vc.add_view("spatialBeta", dataset=dataset).set_props(title="Spatial (Protein)")
    protein_layers = vc.add_view("layerControllerBeta", dataset=dataset).set_props(title="Layers (Protein)")
    protein_features = vc.add_view("featureList", dataset=dataset).set_props(title="Protein features")
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The two spatial views share zoom and target.
    vc.link_views_by_dict([rna_spatial, protein_spatial], {
        "spatialZoom": None,
        "spatialTargetX": None,
        "spatialTargetY": None,
    }, meta=False)
    vc.link_views_by_dict(
        [rna_spatial, rna_layers, rna_features, protein_spatial, protein_layers, protein_features, obs_sets, scatterplot],
        {
            "obsType": "pixel",
        },
        meta=False,
    )
    vc.link_views_by_dict([scatterplot], {"embeddingType": "UMAP"}, meta=False)

    # One color encoding for the pixel segmentations in both spatial views, both feature lists,
    # the cell sets, and the UMAP: selecting a set or a feature updates all of them.
    # Image and segmentation layer opacities are also shared across the two modalities.
    obs_color_encoding, image_opacity, segmentation_opacity = vc.add_coordination(
        "obsColorEncoding", "spatialLayerOpacity", "spatialLayerOpacity",
    )
    obs_color_encoding.set_value("geneSelection")
    image_opacity.set_value(1.0)
    segmentation_opacity.set_value(1.0)
    vc.link_views_by_dict([obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)

    # Each spatial view shows the tissue image and the pixels colored by one modality.
    for modality, spatial, layers, features, feature_type, feature in [
        ("rna", rna_spatial, rna_layers, rna_features, "gene", "Hbb-y"),
        ("protein", protein_spatial, protein_layers, protein_features, "protein", "CD326-Ep-CAM"),
    ]:
        f_type, f_value_type, f_selection = vc.add_coordination(
            "featureType", "featureValueType", "featureSelection",
        )
        f_type.set_value(feature_type)
        f_value_type.set_value("expression")
        f_selection.set_value([feature])
        vc.link_views_by_dict([features], {
            "featureType": f_type,
            "featureValueType": f_value_type,
            "featureSelection": f_selection,
            "obsColorEncoding": obs_color_encoding,
        }, meta=False)
        if modality == "rna":
            # The UMAP is computed from RNA, so color it by the RNA feature selection.
            vc.link_views_by_dict([scatterplot], {
                "featureType": f_type,
                "featureValueType": f_value_type,
                "featureSelection": f_selection,
                "obsColorEncoding": obs_color_encoding,
            }, meta=False)
        vc.link_views_by_dict([spatial, layers], {
            "imageLayer": CL([{
                "photometricInterpretation": "RGB",
                "spatialLayerOpacity": image_opacity,
            }]),
            "segmentationLayer": CL([{
                "spatialLayerOpacity": segmentation_opacity,
                "segmentationChannel": CL([{
                    "obsType": "pixel",
                    "featureType": f_type,
                    "featureValueType": f_value_type,
                    "featureSelection": f_selection,
                    "obsColorEncoding": obs_color_encoding,
                    "spatialChannelOpacity": 0.8,
                    "spatialSegmentationFilled": True,
                    "spatialChannelVisible": True,
                }]),
            }]),
        }, scope_prefix=f"init_{modality}_")

    vc.layout(hconcat(
        vconcat(
            hconcat(
                rna_spatial,
                vconcat(
                    rna_layers,
                    rna_features,
                ),
            ),
            scatterplot,
        ),
        vconcat(
            hconcat(
                protein_spatial,
                vconcat(
                    protein_layers,
                    protein_features,
                ),
            ),
            hconcat(
                obs_sets,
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
