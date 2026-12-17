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

from vitessce import VitessceConfig, AnnDataWrapper, MultivecZarrWrapper, hconcat, vconcat

BASE_URL = "{{ base_url }}"
MUDATA_URL = f"{BASE_URL}/pbmc_multiome_10x.h5mu.zarr"


DESCRIPTION_MD = (
    "This dataset contains joint chromatin accessibility and gene expression of human peripheral blood mononuclear cells (PBMCs) from a healthy donor, profiled with 10x Genomics Single Cell Multiome ATAC + Gene Expression."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="10x Multiome PBMC (granulocytes removed, 10k)",
        description=(
            "10x Genomics Single Cell Multiome ATAC + Gene Expression of human PBMCs (Cell Ranger ARC 2.0.0); "
            "RNA expression, ATAC gene activity, and pseudobulk ATAC profiles per cell type"
        ),
    )
    dataset = vc.add_dataset(name="10x Multiome")
    # Each MuData modality is an AnnData object within the MuData-Zarr store.
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{MUDATA_URL}/mod/rna",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["RNA UMAP"],
        obs_set_paths=["obs/cell_type", "obs/leiden", "obs/leiden_atac"],
        obs_set_names=["Cell Type", "RNA Leiden", "ATAC Leiden"],
        obs_feature_matrix_path="X",
        coordination_values={"obsType": "cell", "featureType": "gene", "featureValueType": "expression"},
    ))
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{MUDATA_URL}/mod/atac",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["ATAC UMAP"],
        obs_feature_matrix_path="X",
        coordination_values={"obsType": "cell", "featureType": "gene activity", "featureValueType": "accessibility"},
    ))
    # Pseudobulk ATAC profiles per cell type.
    dataset.add_object(MultivecZarrWrapper(
        zarr_url=f"{BASE_URL}/pbmc_multiome_10x.genomic-profiles.zarr",
    ))

    rna_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    atac_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    gene_list = vc.add_view("featureList", dataset=dataset)
    gene_activity_list = vc.add_view("featureList", dataset=dataset)
    genomicprofiles = vc.add_view("genomicProfiles", dataset=dataset).set_props(assembly="hg38")
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    all_cell_views = [rna_scatterplot, atac_scatterplot, obs_sets, gene_list, gene_activity_list, obs_set_sizes]
    vc.link_views_by_dict(all_cell_views, {"obsType": "cell"}, meta=False)
    # All views share the cell set selection and the color encoding,
    # so that selecting a cell set (or a feature) recolors both scatterplots.
    vc.link_views_by_dict(all_cell_views + [genomicprofiles], {"obsColorEncoding": "cellSetSelection", "obsSetSelection": None}, meta=False)

    vc.link_views_by_dict([rna_scatterplot, gene_list], {
        "featureType": "gene",
        "featureValueType": "expression",
        "featureSelection": None,
    }, meta=False)
    vc.link_views_by_dict([atac_scatterplot, gene_activity_list], {
        "featureType": "gene activity",
        "featureValueType": "accessibility",
        "featureSelection": None,
    }, meta=False)
    vc.link_views_by_dict([rna_scatterplot], {"embeddingType": "RNA UMAP"}, meta=False)
    vc.link_views_by_dict([atac_scatterplot], {"embeddingType": "ATAC UMAP"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            rna_scatterplot,
            atac_scatterplot,
        ),
        hconcat(
            obs_sets,
            gene_list,
            gene_activity_list,
        ),
        hconcat(
            genomicprofiles,
            vconcat(
                obs_set_sizes,
                description,
                split=[3, 1],
            ),
            split=[8, 4],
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
