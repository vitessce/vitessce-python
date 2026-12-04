# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "spatialdata==0.7.3",
#   "anndata==0.12.19",  # anndata 0.13 exposes X as layers[None], which spatialdata 0.7.3 TableModel.parse rejects.
#   "scanpy",
#   "scikit-misc",
#   "igraph",
#   "leidenalg",
#   "h5py",
#   "dask",
#   "numpy",
#   "pandas",
#   "scipy",
# ]
# ///
"""Convert the Open-ST adult mouse hippocampus "by cell" h5ad to a SpatialData store.

The Open-ST pipeline (`openst segment` + `openst transcript_assign`) writes one h5ad with
the cell-by-gene counts of the image-segmented cells, plus the aligned H&E staining image
and its segmentation mask in `uns/spatial`:
- uns/spatial/staining_image: (y, x, 3) uint8 H&E image,
- uns/spatial/staining_image_mask: (y, x) int64 segmentation mask; its labels are obs/cell_ID_mask,
- obsm/spatial: cell centroids as (row, column) in staining image pixels.
Cell ID 0 is the background (all transcripts not assigned to any cell) and is dropped.
1 image pixel = 0.345 um
(https://rajewsky-lab.github.io/openst/latest/examples/adult_mouse/pairwise_alignment/).

We read only these elements with h5py, which skips the per-spot mapping in `uns`
(`indices_joined_spatial_units`, `spatial_units_obs_names`; ~20 million spots).

Output elements (the "global" coordinate system is in microns):
- images/image: H&E image (multiscale, RGB).
- labels/cell_labels: segmentation mask (multiscale), annotated by tables/table.
- tables/table: log-normalized expression (X) and raw counts (layers/counts),
  with QC metrics, Leiden clusters, and UMAP computed here with Scanpy.
"""
import argparse

import anndata as ad
import dask.array as da
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from anndata.io import read_elem
from scipy import sparse
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, Labels2DModel, TableModel
from spatialdata.transformations import Scale

MICRONS_PER_PIXEL = 0.345
SCALE_FACTORS = [2, 2, 2, 2, 2]
OBS_COLUMNS = ["n_genes_by_counts", "total_counts", "pct_counts_mt", "n_reads"]


def make_table(h5):
    obs = read_elem(h5["obs"])
    var = read_elem(h5["var"])
    X = read_elem(h5["X"])
    centroids_rc = h5["obsm/spatial"][:]

    keep = obs["cell_ID_mask"].to_numpy() != 0
    obs = obs.loc[keep, ["cell_ID_mask"] + OBS_COLUMNS].copy()
    obs.index = obs.index.astype(str)
    adata = ad.AnnData(
        X=sparse.csr_matrix(X[keep], dtype=np.float32),
        obs=obs,
        var=pd.DataFrame(index=var.index.astype(str)),
        obsm={"spatial": (centroids_rc[keep][:, ::-1] * MICRONS_PER_PIXEL).astype(np.float32)},
    )
    adata.var_names_make_unique()
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.filter_cells(adata, min_counts=1)
    print(f"Table after filtering: {adata}")

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat_v3", layer="counts")
    sc.tl.pca(adata, n_comps=50, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=0)
    sc.tl.umap(adata, random_state=0)
    sc.tl.leiden(adata, resolution=1.0, flavor="igraph", n_iterations=2, random_state=0)

    table = ad.AnnData(
        # Column-oriented, so that Vitessce can load a single gene's values efficiently.
        X=sparse.csc_matrix(adata.X, dtype=np.float32),
        obs=adata.obs[["cell_ID_mask", "leiden"] + OBS_COLUMNS].rename(columns={"cell_ID_mask": "cell_id"}),
        var=adata.var[["highly_variable", "n_cells"]].copy(),
        layers={"counts": sparse.csc_matrix(adata.layers["counts"], dtype=np.float32)},
        obsm={"spatial": adata.obsm["spatial"], "X_umap": adata.obsm["X_umap"].astype(np.float32)},
    )
    table.obs["cell_id"] = table.obs["cell_id"].astype(np.int64)
    table.obs["region"] = pd.Categorical(["cell_labels"] * table.n_obs)
    return TableModel.parse(table, region="cell_labels", region_key="region", instance_key="cell_id")


def convert(input_path, output_path):
    scale = {"global": Scale([MICRONS_PER_PIXEL, MICRONS_PER_PIXEL], axes=("x", "y"))}
    with h5py.File(input_path, "r") as h5:
        table = make_table(h5)
        image = h5["uns/spatial/staining_image"][:]  # (y, x, 3) uint8
        mask = h5["uns/spatial/staining_image_mask"][:]  # (y, x) int64
    assert image.shape[:2] == mask.shape, (image.shape, mask.shape)
    assert mask.max() < np.iinfo(np.uint32).max
    mask = mask.astype(np.uint32)
    missing = set(table.obs["cell_id"]) - set(np.unique(mask).tolist())
    assert not missing, f"{len(missing)} cells are not in the segmentation mask"

    sdata = SpatialData(
        images={
            "image": Image2DModel.parse(
                da.from_array(np.moveaxis(image, -1, 0), chunks=(3, 1024, 1024)), dims=("c", "y", "x"),
                c_coords=["r", "g", "b"], scale_factors=SCALE_FACTORS, chunks=(3, 1024, 1024), transformations=scale,
            ),
        },
        labels={
            "cell_labels": Labels2DModel.parse(
                da.from_array(mask, chunks=(1024, 1024)), dims=("y", "x"),
                scale_factors=SCALE_FACTORS, chunks=(1024, 1024), transformations=scale,
            ),
        },
        tables={"table": table},
    )
    sdata.write(output_path, overwrite=True)
    print(sdata)
    print(sdata["table"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Input Open-ST by-cell .h5ad file")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    convert(args.input, args.output)
