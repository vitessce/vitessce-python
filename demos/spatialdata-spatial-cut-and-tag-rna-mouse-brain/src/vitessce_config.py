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
SDATA_URL = f"{BASE_URL}/spatial_cut_and_tag_rna_mouse_brain_h3k27me3.spatialdata.zarr"


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Spatial CUT&Tag-RNA-seq mouse brain, H3K27me3 (Zhang et al. 2023)",
        description=(
            "H3K27me3 CUT&Tag gene scores and RNA co-profiled in 20 um pixels of P22 mouse brain "
            "(GEO GSE205055, samples GSM6704978 and GSM6753044)"
        ),
    )
    # Both tables annotate the same `pixels` shapes element.
    rna = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/tissue_image",
        table_path="tables/rna",
        region="pixels",
        obs_feature_matrix_path="tables/rna/X",
        obs_segmentations_path="shapes/pixels",
        obs_set_paths=["tables/rna/obs/rna_leiden", "tables/rna/obs/cut_and_tag_leiden"],
        obs_set_names=["Leiden (RNA)", "Leiden (H3K27me3)"],
        obs_embedding_paths=["tables/rna/obsm/X_umap_rna", "tables/rna/obsm/X_umap_cut_and_tag"],
        obs_embedding_names=["UMAP (RNA)", "UMAP (H3K27me3)"],
        coordinate_system="global",
        coordination_values={"obsType": "pixel", "featureType": "gene", "featureValueType": "expression"},
    )
    cut_and_tag = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/cut_and_tag",
        region="pixels",
        obs_feature_matrix_path="tables/cut_and_tag/X",
        coordination_values={"obsType": "pixel", "featureType": "geneScore", "featureValueType": "score"},
    )
    dataset = vc.add_dataset(name="Spatial CUT&Tag-RNA-seq mouse brain, H3K27me3 (Zhang et al. 2023)").add_object(rna).add_object(cut_and_tag)

    rna_spatial = vc.add_view("spatialBeta", dataset=dataset).set_props(title="Spatial (RNA)")
    rna_layers = vc.add_view("layerControllerBeta", dataset=dataset).set_props(title="Layers (RNA)")
    rna_features = vc.add_view("featureList", dataset=dataset).set_props(title="RNA features")
    ct_spatial = vc.add_view("spatialBeta", dataset=dataset).set_props(title="Spatial (H3K27me3 gene score)")
    ct_layers = vc.add_view("layerControllerBeta", dataset=dataset).set_props(title="Layers (H3K27me3 gene score)")
    ct_features = vc.add_view("featureList", dataset=dataset).set_props(title="H3K27me3 gene score features")
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    rna_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    ct_scatterplot = vc.add_view("scatterplot", dataset=dataset)

    # The two spatial views share zoom and target.
    vc.link_views([rna_spatial, ct_spatial], ["spatialZoom", "spatialTargetX", "spatialTargetY"], [None, None, None])
    vc.link_views(
        [rna_spatial, rna_layers, rna_features, ct_spatial, ct_layers, ct_features, obs_sets, rna_scatterplot, ct_scatterplot],
        ["obsType"],
        ["pixel"],
    )
    vc.link_views([rna_scatterplot], ["embeddingType"], ["UMAP (RNA)"])
    vc.link_views([ct_scatterplot], ["embeddingType"], ["UMAP (H3K27me3)"])

    # One color encoding for the pixel segmentations in both spatial views, both feature lists,
    # the cell sets, and both UMAPs: selecting a set or a feature updates all of them.
    # Image and segmentation layer opacities are also shared across the two modalities.
    obs_color_encoding, image_opacity, segmentation_opacity = vc.add_coordination(
        "obsColorEncoding", "spatialLayerOpacity", "spatialLayerOpacity",
    )
    obs_color_encoding.set_value("geneSelection")
    image_opacity.set_value(1.0)
    segmentation_opacity.set_value(1.0)
    obs_sets.use_coordination(obs_color_encoding)

    # Each spatial view shows the tissue image and the pixels colored by one modality.
    # TODO: do not use a for loop over modalities
    for modality, spatial, layers, features, scatterplot, feature_type, feature_value_type, feature in [
        ("rna", rna_spatial, rna_layers, rna_features, rna_scatterplot, "gene", "expression", "Mbp"),
        ("cut_and_tag", ct_spatial, ct_layers, ct_features, ct_scatterplot, "geneScore", "score", "Hoxa9"),
    ]:
        f_type, f_value_type, f_selection = vc.add_coordination(
            "featureType", "featureValueType", "featureSelection",
        )
        f_type.set_value(feature_type)
        f_value_type.set_value(feature_value_type)
        f_selection.set_value([feature])
        for view in [features, scatterplot]:
            view.use_coordination(f_type, f_value_type, f_selection, obs_color_encoding)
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
            # TODO: use get_initial_coordination_scope_prefix here
        }, scope_prefix=f"init_{modality}_")

    vc.layout(vconcat(
        hconcat(
            rna_spatial,
            vconcat(
                rna_layers,
                rna_features,
            ),
            ct_spatial,
            vconcat(
                ct_layers,
                ct_features,
            ),
        ),
        hconcat(
            rna_scatterplot,
            ct_scatterplot,
            obs_sets,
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
