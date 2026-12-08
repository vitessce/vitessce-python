# Stellaromics Pyxa (small demo region)

3D in situ spatial transcriptomics from the Stellaromics Pyxa platform: the `small/` demo region, about 1310 x 443 x 130 µm, with 4,372 cells and 395,667 transcripts.

The pipeline subsets every element to the middle-most z-plane of the DAPI image (plane 131 of 263, z = 64.5 to 65 µm) and visualizes it in 2D: the image plane, the cell polygons and transcripts in that plane (935 cells, 2,680 transcripts), and the table rows for those cells. Leiden clusters and the UMAP are computed from all cells before subsetting, and the per-cell counts cover the whole cell, summed over z.

## Data source
Dataset: Stellaromics Pyxa demo dataset (`small/` folder, the "full demo region"), provided by Stellaromics on Hugging Face. https://huggingface.co/datasets/Stellaromics/demo
- Files downloaded by this pipeline (~290 MB, not gated):
  - https://huggingface.co/datasets/Stellaromics/demo/resolve/main/small/cell_assigned_gene_v1.csv
  - https://huggingface.co/datasets/Stellaromics/demo/resolve/main/small/cell_by_gene_v1.csv
  - https://huggingface.co/datasets/Stellaromics/demo/resolve/main/small/cell_metadata_v1.csv
  - https://huggingface.co/datasets/Stellaromics/demo/resolve/main/small/segmentation_geometries_v1.parquet
  - https://huggingface.co/datasets/Stellaromics/demo/resolve/main/small/mosaic_3d.ome.zarr.zip (multiscale DAPI, OME-Zarr v0.5, zipped)

## Data sharing policy
BSD 3-Clause
