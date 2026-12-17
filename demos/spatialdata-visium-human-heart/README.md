# Visium adult human heart (CELLxGENE)

10x Genomics Visium (Spatial Gene Expression V1) section of adult human heart (sample `HCAHeartST13233999`), with the full-resolution H&E image, per-spot region annotations, and cell2location cell type abundance estimates, stored as a SpatialData Zarr store.

## Data source
Dataset: CELLxGENE Discover dataset `fe5b3268-ddd8-415a-9432-f1f95bfdb500`, from the collection "Spatially resolved multiomics of human cardiac niches" (https://cellxgene.cziscience.com/collections/3116d060-0a8e-4767-99bb-e866badea1ed).
- Files downloaded by this pipeline:
  - `https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2025-11-08/h5ads/fe5b3268-ddd8-415a-9432-f1f95bfdb500.h5ad` (~226 MB; CELLxGENE Census release 2025-11-08, no login)
- Publication: Kanemaru K, Cranley J, Muraro D, et al. "Spatially resolved multiomics of human cardiac niches." *Nature* 619, 801–810 (2023). [doi:10.1038/s41586-023-06311-1](https://doi.org/10.1038/s41586-023-06311-1)

## Processing
`src/h5ad_to_spatialdata.py` keeps the 2,913 spots under tissue and writes:
- `images/fullres_image`: the full-resolution H&E image from `uns/spatial`, as a multiscale image.
- `shapes/spots`: the spots as circles (radius = half of `spot_diameter_fullres`).
- `tables/table`: log-normalized expression (CSC) with gene symbols, raw counts in `layers/counts`, and the top 500 highly variable genes (`var/highly_variable`).
- `tables/cell_abundance`: the cell2location abundance estimates of 72 cell types.

## Data sharing policy
CC BY 4.0
