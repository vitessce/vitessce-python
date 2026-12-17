# MERSCOPE human skin (S-BIAD2376)

Vizgen MERSCOPE (MERFISH) data of normal adult human skin on a 499-gene panel, with the study's Baysor cell segmentation (3,003 cells), five mosaic stains (DAPI, PolyT, and three cell boundary stains), and the detected transcripts, stored as a SpatialData Zarr store.

## Data source
Dataset: BioImage Archive [S-BIAD2376](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD2376), run `202311011251_D082--5-8--11012023_VMSC02301`, `region_0`.
- Files downloaded by this pipeline (from `https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/376/S-BIAD2376/Files/nsatlas/merfish/202311011251_D082--5-8--11012023_VMSC02301/region_0/`, ~6 GB in total):
  - `baysor_cell_by_gene.csv`, `baysor_cell_metadata.csv`, `baysor_micron_space.parquet`, `detected_transcripts.csv`
  - `images/micron_to_mosaic_pixel_transform.csv`, `images/mosaic_{DAPI,PolyT,Cellbound1,Cellbound2,Cellbound3}_z3.tif` (1.2 GB each)
- Publication: Restrepo P, et al. "A single-cell spatial census of human skin anatomy." *Nature Genetics* (2026). [doi:10.1038/s41588-026-02552-8](https://doi.org/10.1038/s41588-026-02552-8)

## Processing
`src/to_spatialdata.py` reads the region with the spatialdata-io MERSCOPE reader (the Baysor tables are linked under the standard MERSCOPE file names), adds the Baysor cell boundaries at z-plane 3 (the plane of the mosaics), computes Leiden clusters and a UMAP, and morton-sorts the transcripts.

Note: the transcripts' `cell_id` column refers to the default MERSCOPE segmentation, not to the Baysor cells.

## Data sharing policy
CC BY 4.0
