# Xenium osteosarcoma, T0 resection block B3 (sid-osteosarc)

10x Genomics Xenium data of one patient's osteosarcoma on a custom 428-gene panel (osteoblast, immune, and drug-target genes, plus probes for the tumour's own mutations and for T-cell receptor clonotypes): an FFPE section from block B3 of the December 2022 resection at diagnosis (slide 0078011; 318,320 cells, ~96 million transcripts). Stored as a SpatialData Zarr store.

## Data source
Dataset: Sid Sijbrandij's osteosarcoma dataset, Registry of Open Data on AWS: https://registry.opendata.aws/sid-osteosarc/ (sample catalog: https://osteosarc.com/data/).
- Files downloaded by this pipeline (public bucket `sid-sijbrandij-osteosarc-dataset`, prefix `xenium/T0/output-XETG00279__0078011__B3__20260211__182948/`, ~3.9 GB): `experiment.xenium`, `gene_panel.json`, `metrics_summary.csv`, `cells.parquet`, `cell_boundaries.parquet`, `nucleus_boundaries.parquet`, `transcripts.parquet` (1.25 GB), `cell_feature_matrix.h5`, `analysis.zarr.zip`, `cells.zarr.zip` (360 MB; needed by the spatialdata-io reader), and the images in `morphology_focus/` (listed through the S3 API). The 26 GB `morphology.ome.tif` z-stack is not downloaded.
- Five more Xenium sections of the same patient (T0 block C3, T1, T2, and two T3 slides) are in the bucket; change `RUN_PREFIX` in the Snakefile to process another.

## Processing
`src/to_spatialdata.py` reads the run with the spatialdata-io Xenium reader, makes the table annotate the cell boundaries, adds the clusterings from `analysis.zarr.zip`, and adds morton-sorted transcripts (quality value ≥ 20).

Not tested end to end: written from the file listing only.

## Data sharing policy
CC0 1.0
