# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
#   "spatialdata==0.7.3",
#   "anndata>=0.12,<0.13",  # anndata 0.13 (X as a None-keyed layer) breaks spatialdata 0.7.3 table validation
#   "pandas",
#   "geopandas",
#   "scipy",
#   "scanpy",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Convert one coronal section of the Allen ABC atlas MERFISH dataset (C57BL6J-638850) to SpatialData.

- Cells are the exact intersection of the section's annotation rows and expression matrix rows
  (matched by cell label), ordered lexicographically by cell label.
- Expression is Allen's log2 values for the 500 measured genes (the 50 blank probes are excluded).
- UMAP is computed from a 30-component randomized PCA of that expression.
- Allen classes are grouped into broad cell groups, and CCF parcels into broad regions.
"""
import argparse
import shutil
from os.path import isdir

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csc_matrix
from shapely.geometry import Point
from spatialdata import SpatialData
from spatialdata.models import ShapesModel, TableModel
from spatialdata.transformations import Identity

SEED = 42

# The ABC atlas does not distribute cell segmentations for this dataset, only per-cell centroids.
# We represent each cell as a circle. Approximate cell radius in micrometers.
CELL_RADIUS_UM = 5.0

# Glutamatergic and GABAergic classes are grouped by their atlas name suffix.
ADDITIONAL_CELL_GROUPS = {
    "21 MB Dopa": "Dopaminergic cells",
    "22 MB-HB Sero": "Serotonergic cells",
    "30 Astro-Epen": "Astrocytes & ependymal",
    "31 OPC-Oligo": "Oligodendrocyte lineage",
    "32 OEC": "Olfactory ensheathing cells",
    "33 Vascular": "Vascular",
    "34 Immune": "Immune",
}

# Gray matter uses CCF division names. Fiber tracts and ventricles are kept distinct,
# and the two CCF categories for unassigned tissue are combined.
CCF_CATEGORY_GROUPS = {
    "fiber tracts": "Fiber tracts",
    "ventricular systems": "Ventricles",
    "brain, unassigned": "Unassigned",
    "unassigned": "Unassigned",
}
NO_CCF_ASSIGNMENT = "No CCF assignment"

METADATA_COLS = [
    "cell_label", "brain_section_label", "x", "y",
    "neurotransmitter", "class", "subclass", "supertype", "cluster",
    "average_correlation_score",
]
ANNOTATION_COLS = ["neurotransmitter", "class", "subclass", "supertype", "cluster", "cell_group", "ccf_region"]


def broad_cell_group(atlas_class):
    if atlas_class.endswith(" Glut"):
        return "Glutamatergic classes"
    if atlas_class.endswith(" GABA"):
        return "GABAergic classes"
    return ADDITIONAL_CELL_GROUPS.get(atlas_class, atlas_class)


def read_section_metadata(metadata_path, section):
    # The metadata CSV covers all sections (~1 GB), so read it in chunks and keep one section.
    chunks = pd.read_csv(
        metadata_path,
        usecols=METADATA_COLS,
        dtype={"cell_label": str, "brain_section_label": str},
        chunksize=500_000,
    )
    obs = pd.concat(chunk[chunk["brain_section_label"] == section] for chunk in chunks)
    if obs.empty or not obs["cell_label"].is_unique:
        raise ValueError(f"Expected unique cell labels for {section}")
    return obs.set_index("cell_label")


def read_regions(ccf_coordinates_path, ccf_region_names_path, cell_labels):
    names = pd.read_csv(ccf_region_names_path, dtype={"parcellation_index": int})
    region_by_index = pd.Series(
        np.where(
            names["category"] == "Basic cell groups and regions",
            names["division"],
            names["category"].map(lambda c: CCF_CATEGORY_GROUPS.get(c, c)),
        ),
        index=names["parcellation_index"],
    )
    coords = pd.read_csv(
        ccf_coordinates_path,
        usecols=["cell_label", "parcellation_index"],
        dtype={"cell_label": str, "parcellation_index": int},
    )
    coords = coords[coords["cell_label"].isin(cell_labels)]
    if not coords["cell_label"].is_unique:
        raise ValueError("Duplicate CCF annotations")
    regions = coords.set_index("cell_label")["parcellation_index"].map(region_by_index)
    return regions.reindex(cell_labels).fillna(NO_CCF_ASSIGNMENT).to_numpy()


def process(section, expression_path, metadata_path, ccf_coordinates_path, ccf_region_names_path, output_path):
    obs = read_section_metadata(metadata_path, section)

    # Allen log2 expression (CSR, cells x 550 features, var indexed by Ensembl gene ID).
    adata = ad.read_h5ad(expression_path)
    # Keep the 500 measured genes (Ensembl IDs) and drop the 50 "Blank-*" probes.
    measured = adata.var_names.str.startswith("ENSMUSG")
    if measured.sum() != 500:
        raise ValueError(f"Expected 500 measured genes, found {measured.sum()}")

    # The expression and annotation releases cover slightly different sets of cells.
    cell_labels = np.sort(adata.obs_names.intersection(obs.index).to_numpy().astype(str))
    print(f"Matched {len(cell_labels):,} cells from {len(obs):,} annotations and {adata.n_obs:,} expression rows")
    adata = adata[cell_labels, measured].copy()
    obs = obs.loc[cell_labels]

    X = adata.X.astype(np.float32)
    if not np.isfinite(X.data).all() or (X.data < 0).any():
        raise ValueError("Expected finite, nonnegative log2 expression values")

    # Use gene symbols as the var index (for display in Vitessce).
    var = pd.DataFrame(
        {"gene_identifier": adata.var_names.astype(str)},
        index=pd.Index(adata.var["gene_symbol"].astype(str).to_numpy()),
    )

    obs["cell_group"] = obs["class"].astype(str).map(broad_cell_group)
    obs["ccf_region"] = read_regions(ccf_coordinates_path, ccf_region_names_path, cell_labels)
    obs = obs.rename(columns={"average_correlation_score": "mapping_score"})
    for col in ANNOTATION_COLS:
        obs[col] = obs[col].fillna("NA").astype(str).astype("category")

    # Coordinates are section-local millimeters (y increasing downward). Convert to micrometers.
    x_um = obs["x"].to_numpy() * 1000.0
    y_um = obs["y"].to_numpy() * 1000.0
    obs = obs.rename(columns={"x": "x_mm", "y": "y_mm"})

    # Dense X for the randomized PCA (~120k cells x 500 genes of float32, ~240 MB).
    table = ad.AnnData(X=X.toarray(), obs=obs, var=var)
    table.var_names_make_unique()

    # Fit the embedding on measured gene expression alone.
    print("Computing PCA and UMAP", flush=True)
    sc.tl.pca(table, n_comps=30, svd_solver="randomized", random_state=SEED)
    sc.pp.neighbors(table, n_neighbors=20, use_rep="X_pca", metric="euclidean", random_state=SEED)
    sc.tl.umap(table, min_dist=0.25, random_state=SEED)
    # The neighbor graph is only needed to compute the UMAP, so do not write it to the store.
    del table.obsp["connectivities"], table.obsp["distances"], table.uns["neighbors"]
    table.obsm["X_pca"] = table.obsm["X_pca"].astype(np.float32)
    table.obsm["X_umap"] = table.obsm["X_umap"].astype(np.float32)

    # Vitessce loads one gene (column) at a time, which is efficient for CSC matrices.
    table.X = csc_matrix(table.X)
    table.obsm["spatial"] = np.column_stack([x_um, y_um]).astype(np.float32)

    # Shapes: one circle per cell.
    circles = gpd.GeoDataFrame(
        {"radius": np.full(table.n_obs, CELL_RADIUS_UM, dtype=np.float32)},
        geometry=[Point(x, y) for x, y in zip(x_um, y_um)],
        index=pd.Index(cell_labels, name="cell_id"),
    )
    shapes = ShapesModel.parse(circles, transformations={"global": Identity()})

    table.obs["region"] = pd.Categorical(["cell_circles"] * table.n_obs)
    table.obs["cell_id"] = cell_labels
    table = TableModel.parse(table, region="cell_circles", region_key="region", instance_key="cell_id")

    sdata = SpatialData(shapes={"cell_circles": shapes}, tables={"table": table})

    if isdir(output_path):
        shutil.rmtree(output_path)
    sdata.write(output_path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-s', '--section', type=str, required=True, help='Brain section label, e.g., C57BL6J-638850.38')
    parser.add_argument('-e', '--expression', type=str, required=True, help='Per-section log2 expression .h5ad file')
    parser.add_argument('-m', '--metadata', type=str, required=True, help='cell_metadata_with_cluster_annotation.csv')
    parser.add_argument('-c', '--ccf-coordinates', type=str, required=True, help='reconstructed_coordinates.csv')
    parser.add_argument('-r', '--ccf-region-names', type=str, required=True, help='parcellation_to_parcellation_term_membership_name.csv')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    args = parser.parse_args()
    process(args.section, args.expression, args.metadata, args.ccf_coordinates, args.ccf_region_names, args.output)
