# Visium CytAssist human breast cancer (SpatialData sandbox)

10x Genomics Visium CytAssist section of FFPE human breast cancer (4,992 spots, 18,085 genes) with its full-resolution H&E image, stored as a SpatialData Zarr store.

## Data source
Dataset: "CytAssist FFPE Human Breast Cancer", from the 10x Genomics human breast preview datasets, which pair Visium CytAssist with Xenium and single-cell data on serial sections. https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast
- Files downloaded by this pipeline:
  - `https://exampledata.scverse.org/spatialdata/spatialdata-sandbox/visium_associated_xenium_io_spatialdata_0.7.1.zip` (~1 GB)
- Publication: Janesick A, Shelansky R, Gottscho AD, et al. "High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis." *Nature Communications* 14, 8353 (2023). [doi:10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x)
- Mirror: the [scverse SpatialData sandbox](https://spatialdata.scverse.org/en/stable/tutorials/notebooks/datasets/README.html) (dataset `visium_associated_xenium_io`).

## Processing
`src/process_table.py` log-normalizes the counts (raw counts kept in `layers/counts`), and computes the top 500 highly variable genes, plus Leiden clusters and a UMAP for the spots under tissue.

## Data sharing policy
CC BY 4.0
