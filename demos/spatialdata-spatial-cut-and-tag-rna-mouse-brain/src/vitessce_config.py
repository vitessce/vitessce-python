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
    get_initial_coordination_scope_prefix,
    hconcat,
    vconcat,
)

BASE_URL = "{{ base_url }}"
SDATA_URL = f"{BASE_URL}/spatial_cut_and_tag_rna_mouse_brain_h3k27me3.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains spatial co-profiling of the histone mark H3K27me3 and gene expression in a postnatal day 22 (P22) mouse brain section, using the DBiT-based Spatial CUT&Tag-RNA-seq method. "
    "The data are described in [Zhang et al., Nature 2023](https://doi.org/10.1038/s41586-023-05795-1)."
)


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
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The two spatial views share zoom and target.
    vc.link_views_by_dict([rna_spatial, ct_spatial], {
        "spatialZoom": None,
        "spatialTargetX": None,
        "spatialTargetY": None,
    }, meta=False)
    vc.link_views_by_dict(
        [rna_spatial, rna_layers, rna_features, ct_spatial, ct_layers, ct_features, obs_sets, rna_scatterplot, ct_scatterplot],
        {
            "obsType": "pixel",
        },
        meta=False,
    )
    vc.link_views_by_dict([rna_scatterplot], {"embeddingType": "UMAP (RNA)"}, meta=False)
    vc.link_views_by_dict([ct_scatterplot], {"embeddingType": "UMAP (H3K27me3)"}, meta=False)

    # One color encoding for the pixel segmentations in both spatial views, both feature lists,
    # the cell sets, and both UMAPs: selecting a set or a feature updates all of them.
    # Image and segmentation layer opacities are also shared across the two modalities.
    obs_color_encoding, image_opacity, segmentation_opacity = vc.add_coordination(
        "obsColorEncoding", "spatialLayerOpacity", "spatialLayerOpacity",
    )
    obs_color_encoding.set_value("geneSelection")
    image_opacity.set_value(1.0)
    segmentation_opacity.set_value(1.0)
    vc.link_views_by_dict([obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)

    # Each spatial view shows the tissue image and the pixels colored by one modality.
    # RNA: features, coloring of the UMAP, and coloring of the pixels in the RNA spatial view.
    rna_f_type, rna_f_value_type, rna_f_selection = vc.add_coordination(
        "featureType", "featureValueType", "featureSelection",
    )
    rna_f_type.set_value("gene")
    rna_f_value_type.set_value("expression")
    rna_f_selection.set_value(["Mbp"])
    vc.link_views_by_dict([rna_features, rna_scatterplot], {
        "featureType": rna_f_type,
        "featureValueType": rna_f_value_type,
        "featureSelection": rna_f_selection,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)

    # H3K27me3 CUT&Tag: likewise, for the gene scores.
    ct_f_type, ct_f_value_type, ct_f_selection = vc.add_coordination(
        "featureType", "featureValueType", "featureSelection",
    )
    ct_f_type.set_value("geneScore")
    ct_f_value_type.set_value("score")
    ct_f_selection.set_value(["Hoxa9"])
    vc.link_views_by_dict([ct_features, ct_scatterplot], {
        "featureType": ct_f_type,
        "featureValueType": ct_f_value_type,
        "featureSelection": ct_f_selection,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)

    image_scope_prefix = get_initial_coordination_scope_prefix("A", "image")
    segmentations_scope_prefix = get_initial_coordination_scope_prefix("A", "obsSegmentations")

    vc.link_views_by_dict([rna_spatial, rna_layers], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
            "spatialLayerOpacity": image_opacity,
        }]),
    }, scope_prefix=image_scope_prefix)
    vc.link_views_by_dict([rna_spatial, rna_layers], {
        "segmentationLayer": CL([{
            "spatialLayerOpacity": segmentation_opacity,
            "segmentationChannel": CL([{
                "obsType": "pixel",
                "featureType": rna_f_type,
                "featureValueType": rna_f_value_type,
                "featureSelection": rna_f_selection,
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelOpacity": 0.8,
                "spatialSegmentationFilled": True,
                "spatialChannelVisible": True,
            }]),
        }]),
    }, scope_prefix=segmentations_scope_prefix)

    vc.link_views_by_dict([ct_spatial, ct_layers], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
            "spatialLayerOpacity": image_opacity,
        }]),
    }, scope_prefix=image_scope_prefix)
    vc.link_views_by_dict([ct_spatial, ct_layers], {
        "segmentationLayer": CL([{
            "spatialLayerOpacity": segmentation_opacity,
            "segmentationChannel": CL([{
                "obsType": "pixel",
                "featureType": ct_f_type,
                "featureValueType": ct_f_value_type,
                "featureSelection": ct_f_selection,
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelOpacity": 0.8,
                "spatialSegmentationFilled": True,
                "spatialChannelVisible": True,
            }]),
        }]),
    }, scope_prefix=segmentations_scope_prefix)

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
            vconcat(
                obs_sets,
                description,
                split=[5, 1],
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
