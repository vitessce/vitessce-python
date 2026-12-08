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

from vitessce import VitessceConfig, AnnDataWrapper, hconcat, vconcat

BASE_URL = "{{ base_url }}"
MUDATA_URL = f"{BASE_URL}/flex_pbmc_cite_seq.h5mu.zarr"


DESCRIPTION_MD = (
    "This dataset contains paired gene expression and cell surface protein profiling (CITE-seq) of human peripheral blood mononuclear cells (PBMCs), using 10x Genomics GEM-X Flex v2 with TotalSeq-C antibodies."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="10x Flex v2 PBMC CITE-seq (TotalSeq-C)",
        description=(
            "Paired gene expression and surface protein (184 TotalSeq-C antibodies) of ~12k human PBMCs "
            "from four samples, profiled with 10x GEM-X Flex v2. Stored as MuData-Zarr; each modality "
            "(mod/rna, mod/prot) is loaded as AnnData-Zarr. Leiden clusters and UMAP computed from RNA; "
            "protein values are CLR-normalized."
        ),
    )
    dataset = vc.add_dataset(name="Flex CITE-seq PBMC", uid="flex-cite-seq-pbmc")
    # Each MuData modality is an AnnData object within the MuData-Zarr store.
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{MUDATA_URL}/mod/rna",
        obs_feature_matrix_path="X",
        obs_embedding_paths=["obsm/X_umap", "obsm/X_umap_prot"],
        obs_embedding_names=["UMAP", "UMAP (protein)"],
        obs_set_paths=["obs/leiden", "obs/sample"],
        obs_set_names=["Leiden Cluster (RNA)", "Sample"],
        coordination_values={"obsType": "cell", "featureType": "gene", "featureValueType": "expression"},
    ))
    dataset.add_object(AnnDataWrapper(
        adata_url=f"{MUDATA_URL}/mod/prot",
        obs_feature_matrix_path="X",
        feature_labels_path="var/target",
        coordination_values={"obsType": "cell", "featureType": "protein", "featureValueType": "abundance"},
    ))

    gene_scatterplot = vc.add_view("scatterplot", dataset=dataset).set_props(title="UMAP (RNA), colored by gene")
    protein_scatterplot = vc.add_view("scatterplot", dataset=dataset).set_props(title="UMAP (RNA), colored by protein")
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    gene_list = vc.add_view("featureList", dataset=dataset).set_props(title="Genes")
    protein_list = vc.add_view("featureList", dataset=dataset).set_props(title="Proteins")
    heatmap = vc.add_view("heatmap", dataset=dataset).set_props(transpose=True)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # Both scatterplots show the same embedding, so also sync their zoom/pan.
    vc.link_views_by_dict([gene_scatterplot, protein_scatterplot], {"embeddingType": "UMAP"}, meta=False)
    vc.link_views_by_dict([gene_scatterplot, protein_scatterplot], {
        "embeddingZoom": None,
        "embeddingTargetX": None,
        "embeddingTargetY": None,
    }, meta=False)
    vc.link_views_by_dict([gene_scatterplot, protein_scatterplot, obs_sets, heatmap, obs_set_sizes], {
        "obsType": "cell",
    }, meta=False)
    vc.link_views_by_dict([gene_scatterplot, gene_list], {
        "featureType": "gene",
        "featureSelection": None,
        "obsColorEncoding": "cellSetSelection",
    }, meta=False)
    vc.link_views_by_dict([gene_scatterplot], {"featureValueType": "expression"}, meta=False)
    vc.link_views_by_dict([protein_scatterplot, protein_list, heatmap], {
        "featureType": "protein",
        "featureSelection": None,
        "obsColorEncoding": "cellSetSelection",
    }, meta=False)
    vc.link_views_by_dict([protein_scatterplot, heatmap], {"featureValueType": "abundance"}, meta=False)

    vc.layout(vconcat(
        hconcat(
            gene_scatterplot,
            protein_scatterplot,
            vconcat(
                description,
                obs_sets,
                split=[1, 4],
            ),
        ),
        hconcat(
            vconcat(
                hconcat(
                    gene_list,
                    protein_list,
                ),
                obs_set_sizes,
                split=[4, 3],
            ),
            heatmap,
            split=[4, 8],
        ),
        split=[5, 7],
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
