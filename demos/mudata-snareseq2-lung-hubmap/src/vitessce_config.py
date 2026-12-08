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
MUDATA_URL = f"{BASE_URL}/snareseq2_lung.h5mu.zarr"


DESCRIPTION_MD = (
    "This dataset contains joint single-nucleus RNA-seq and ATAC-seq of human lung, profiled with SNARE-seq2 by the HuBMAP UCSD TMC. "
    "HuBMAP is described in [HuBMAP Consortium, Nature 2019](https://doi.org/10.1038/s41586-019-1629-x) and [Turner et al., Nature Communications 2026](https://doi.org/10.1038/s41467-026-77835-z)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="SNARE-seq2 human lung (HuBMAP HBM582.RKVK.974)",
        description="Joint single-nucleus RNA + ATAC (SNARE-seq2) of human lung, processed by the HuBMAP Salmon + ArchR + Muon pipeline",
    )
    dataset = vc.add_dataset(name="SNARE-seq2")
    # Each MuData modality is an AnnData object within the MuData-Zarr store.
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{MUDATA_URL}/mod/rna",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["RNA UMAP"],
        obs_set_paths=["obs/cell_type", "obs/leiden_wnn", "obs/leiden_rna", "obs/leiden_atac"],
        obs_set_names=["Cell Type", "Joint (WNN) Leiden", "RNA Leiden", "ATAC Leiden"],
        obs_feature_matrix_path="X",
        feature_labels_path="var/hugo_symbol",
        coordination_values={"obsType": "cell", "featureType": "gene", "featureValueType": "expression"},
    ))
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{MUDATA_URL}/mod/atac",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["ATAC UMAP"],
        obs_feature_matrix_path="X",
        coordination_values={"obsType": "cell", "featureType": "gene score", "featureValueType": "accessibility"},
    ))
    # The joint (WNN) UMAP is stored at the root of the MuData object.
    dataset.add_object(AnnDataWrapper(
        adata_url=MUDATA_URL,
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["Joint (WNN) UMAP"],
        coordination_values={"obsType": "cell"},
    ))
    # Pseudobulk ATAC profiles per cell type.
    dataset.add_object(MultivecZarrWrapper(
        zarr_url=f"{BASE_URL}/snareseq2_lung.genomic-profiles.zarr",
    ))

    wnn_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    rna_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    atac_scatterplot = vc.add_view("scatterplot", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    gene_list = vc.add_view("featureList", dataset=dataset)
    gene_score_list = vc.add_view("featureList", dataset=dataset)
    genomicprofiles = vc.add_view("genomicProfiles", dataset=dataset).set_props(assembly="hg38")
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict(
        [wnn_scatterplot, rna_scatterplot, atac_scatterplot, obs_sets, gene_list, gene_score_list, obs_set_sizes],
        {
            "obsType": "cell",
        },
        meta=False,
    )
    vc.link_views_by_dict([wnn_scatterplot], {"embeddingType": "Joint (WNN) UMAP"}, meta=False)
    vc.link_views_by_dict([rna_scatterplot], {"embeddingType": "RNA UMAP"}, meta=False)
    vc.link_views_by_dict([atac_scatterplot], {"embeddingType": "ATAC UMAP"}, meta=False)
    vc.link_views_by_dict([rna_scatterplot, gene_list], {
        "featureType": "gene",
        "featureValueType": "expression",
        "featureSelection": None,
        "obsColorEncoding": "cellSetSelection",
    }, meta=False)
    vc.link_views_by_dict([atac_scatterplot, gene_score_list], {
        "featureType": "gene score",
        "featureValueType": "accessibility",
        "featureSelection": None,
        "obsColorEncoding": "cellSetSelection",
    }, meta=False)

    vc.layout(hconcat(
        vconcat(
            hconcat(
                wnn_scatterplot,
                rna_scatterplot,
            ),
            hconcat(
                obs_sets,
                gene_list,
            ),
            genomicprofiles,
        ),
        vconcat(
            atac_scatterplot,
            gene_score_list,
            obs_set_sizes,
            description,
            split=[4, 4, 3, 1],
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
