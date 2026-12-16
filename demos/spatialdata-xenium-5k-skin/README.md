# Xenium 5K human skin, atopic dermatitis lesion (S-BIAD4382)

10x Genomics Xenium (Human 5K panel) data of a fresh-frozen biopsy of an atopic dermatitis (eczema) lesion from the lower back, taken before dupilumab treatment (~22,000 cells), with cell and nucleus boundaries, transcripts, the four-stain morphology image, and the Xenium Onboard Analysis clusters, stored as a SpatialData Zarr store.

## Data source
Dataset: BioImage Archive [S-BIAD4382](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD4382), Xenium output `output-XETG00055__0071160__BK65-SKI-21-FO-1-S4-B1__20251204__150948`.
- Files downloaded by this pipeline (from `https://ftp.ebi.ac.uk/pub/databases/biostudies/S-BIAD/382/S-BIAD4382/Files/output-XETG00055__0071160__BK65-SKI-21-FO-1-S4-B1__20251204__150948/`): `experiment.xenium`, `gene_panel.json`, `metrics_summary.csv`, `cells.parquet`, `cell_boundaries.parquet`, `nucleus_boundaries.parquet`, `transcripts.parquet` (108 MB), `cell_feature_matrix.h5`, `analysis.zarr.zip`, and `morphology_focus/morphology_focus_000{0..3}.ome.tif`.
- Publication: Akbarnejad A, Steele L, et al. "Mapping and reprogramming human tissue microenvironments with MintFlow." *bioRxiv* (2025). [doi:10.1101/2025.06.24.661094](https://doi.org/10.1101/2025.06.24.661094)

## Processing
`src/to_spatialdata.py` reads the run with the spatialdata-io Xenium reader, makes the table annotate the cell boundaries, adds the clusterings from `analysis.zarr.zip`, and adds morton-sorted transcripts (quality value ≥ 20).

Not tested end to end: written from the file listing only.

## Data sharing policy
CC0 1.0
