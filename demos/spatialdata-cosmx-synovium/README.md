# CosMx SMI human synovium, rheumatoid arthritis (S-BSST1483)

Bruker (NanoString) CosMx Spatial Molecular Imager data of synovial tissue biopsies on a 960-gene RNA panel: run `Run5654_399G0_32G77`, 19 fields of view, 13 from a patient with active rheumatoid arthritis and 6 from a patient in sustained remission. Stored as a SpatialData Zarr store (cell outlines, transcripts, and a cell-by-gene table). The deposit is a legacy flat-file export without images.

## Data source
Dataset: BioStudies [S-BSST1483](https://www.ebi.ac.uk/biostudies/studies/S-BSST1483).
- Files downloaded by this pipeline (from `https://ftp.ebi.ac.uk/biostudies/fire/S-BSST/483/S-BSST1483/Files/`, ~620 MB in total):
  - `Run5654_399G0_32G77_exprMat_file.csv`, `Run5654_399G0_32G77_metadata_file.csv`, `Run5654_399G0_32G77_fov_positions_file.csv`, `Run5654_399G0_32G77_tx_file.csv` (536 MB), `Run5654_399G0_32G77-polygons.csv`
  - `SampleFOV-condition.csv` (patient and condition of each FOV)
- Publication: MacDonald L, Elmesmari A, Somma D, et al. "Synovial tissue myeloid dendritic cell subsets exhibit distinct tissue-niche localization and function in health and rheumatoid arthritis." *Immunity* 57, 2843–2862 (2024). [doi:10.1016/j.immuni.2024.11.004](https://doi.org/10.1016/j.immuni.2024.11.004)

## Processing
`src/convert_to_spatialdata.py` flips the CosMx y axis (which counts upwards) so the tissue displays as acquired, builds the cell outline polygons, computes Leiden clusters and a UMAP from the counts (the deposit has no annotations), adds each FOV's patient and condition, and morton-sorts the transcripts. Coordinates stay in CosMx pixels, as the export records no pixel size.

## Data sharing policy
CC0 1.0
