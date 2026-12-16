# PhenoCycler-Fusion human tonsil with Mesmer segmentation (S-BIAD2491)

Akoya PhenoCycler-Fusion multiplexed immunofluorescence of FFPE human tonsil (slide 10, field of view 1: a crop with 13 markers and DAPI), with the study's Mesmer cell segmentation (~171,000 cells), per-cell intensities of 26 markers, PhenoGraph clusters, and the authors' manual cluster annotations, stored as a SpatialData Zarr store.

## Data source
Dataset: BioImage Archive [S-BIAD2491](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD2491).
- Files downloaded by this pipeline (from `https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/491/S-BIAD2491/Files/Annotation/`, ~1.15 GB in total):
  - `input/ometiff/slide10_FOV1.ome.tiff` (863 MB)
  - `input/Mesmer_mask/segmentation_mask_10_FOV1.tiff` (154 MB)
  - `input/h5ad/slide_10_adata.h5ad` (109 MB; cells of both FOVs of slide 10)
  - `output/slide_10_adata/clustering_results/ed5c9413-5145-4cbb-937a-5512d62fdc98.csv` (PhenoGraph clusters with annotations)
- Publication: Lee JL, et al. "Large-scale quantitative assessment of tissue preparation and staining conditions for robust multiplexed imaging of FFPE tissue samples." BioImage Archive (2025). [doi:10.6019/S-BIAD2491](https://doi.org/10.6019/S-BIAD2491)

## Processing
`src/to_spatialdata.py` writes the image and the mask as multiscale elements and builds a cell-by-marker table from the FOV 1 cells of the h5ad (`obs/cellLabel` is the mask label), joined with the PhenoGraph clusters and annotations. The crop records no pixel size (the scan it was cut from is 0.507 µm per pixel), so coordinates are in pixels.

Not tested end to end: written from the file metadata only.

## Data sharing policy
CC BY 4.0
