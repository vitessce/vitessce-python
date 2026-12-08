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
    MultivecZarrWrapper,
    CoordinationLevel as CL,
    get_initial_coordination_scope_prefix,
    hconcat,
    vconcat,
)

BASE_URL = "{{ base_url }}"
SDATA_URL = f"{BASE_URL}/spatial_atac_rna_mouse_brain.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains spatial co-profiling of chromatin accessibility and gene expression in a postnatal day 21 (P21) mouse brain section, using the DBiT-based Spatial ATAC-RNA-seq method. "
    "The data are described in Zhang et al., Nature 2023 ([doi.org/10.1038/s41586-023-05795-1](https://doi.org/10.1038/s41586-023-05795-1))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Spatial ATAC-RNA-seq mouse brain (Zhang et al. 2023)",
        description=(
            "Spatial co-profiling of chromatin accessibility and gene expression (20 um pixels) "
            "in a P21/22 mouse brain section, GEO GSE205055"
        ),
    )
    rna = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/tissue_image",
        table_path="tables/rna",
        obs_spots_path="shapes/pixels",
        obs_feature_matrix_path="tables/rna/X",
        obs_set_paths=["tables/rna/obs/rna_cluster", "tables/rna/obs/atac_cluster"],
        obs_set_names=["RNA Cluster", "ATAC Cluster"],
        obs_embedding_paths=["tables/rna/obsm/X_umap"],
        obs_embedding_names=["RNA UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "spot", "featureType": "gene", "featureValueType": "expression"},
    )
    # ATAC gene activity, annotating the same pixels.
    atac = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/atac",
        obs_feature_matrix_path="tables/atac/X",
        obs_embedding_paths=["tables/atac/obsm/X_umap"],
        obs_embedding_names=["ATAC UMAP"],
        coordination_values={"obsType": "spot", "featureType": "gene activity", "featureValueType": "accessibility"},
    )
    dataset = vc.add_dataset(name="Spatial ATAC-RNA-seq").add_object(rna).add_object(atac)
    # Pseudobulk ATAC profiles per RNA cluster.
    dataset.add_object(MultivecZarrWrapper(
        zarr_url=f"{BASE_URL}/spatial_atac_rna_mouse_brain.genomic-profiles.zarr",
    ))

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    gene_list = vc.add_view("featureList", dataset=dataset)
    gene_activity_list = vc.add_view("featureList", dataset=dataset)
    rna_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    atac_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    genomicprofiles = vc.add_view("genomicProfiles", dataset=dataset).set_props(assembly="mm10")
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict(
        [spatial, layer_controller, obs_sets, gene_list, gene_activity_list, rna_scatterplot, atac_scatterplot],
        {
            "obsType": "spot",
        },
        meta=False,
    )
    vc.link_views_by_dict([rna_scatterplot], {"embeddingType": "RNA UMAP"}, meta=False)
    vc.link_views_by_dict([atac_scatterplot], {"embeddingType": "ATAC UMAP"}, meta=False)

    # One color encoding for the spot layer, cell sets, both feature lists, and both UMAPs:
    # selecting a set or a feature updates all of them.
    [obs_color_encoding] = vc.add_coordination("obsColorEncoding")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)
    # RNA: the spot layer, gene list, and RNA UMAP share feature scopes.
    rna_type, rna_value_type, rna_selection = vc.add_coordination("featureType", "featureValueType", "featureSelection")
    rna_type.set_value("gene")
    rna_value_type.set_value("expression")
    rna_selection.set_value(None)
    vc.link_views_by_dict([gene_list, rna_scatterplot], {
        "featureType": rna_type,
        "featureValueType": rna_value_type,
        "featureSelection": rna_selection,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)
    # ATAC gene activity: gene activity list and ATAC UMAP.
    atac_type, atac_value_type, atac_selection = vc.add_coordination("featureType", "featureValueType", "featureSelection")
    atac_type.set_value("gene activity")
    atac_value_type.set_value("accessibility")
    atac_selection.set_value(None)
    vc.link_views_by_dict([gene_activity_list, atac_scatterplot], {
        "featureType": atac_type,
        "featureValueType": atac_value_type,
        "featureSelection": atac_selection,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsType": "spot",
            "featureType": rna_type,
            "featureValueType": rna_value_type,
            "featureSelection": rna_selection,
            "obsColorEncoding": obs_color_encoding,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSpots"))

    vc.layout(vconcat(
        hconcat(
            spatial,
            vconcat(
                layer_controller,
                obs_sets,
            ),
            vconcat(
                gene_list,
                gene_activity_list,
                description,
                split=[3, 3, 2],
            ),
            split=[5, 3, 4],
        ),
        hconcat(
            rna_scatterplot,
            atac_scatterplot,
            genomicprofiles,
            split=[3, 3, 6],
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
