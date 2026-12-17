# Atera WTA human breast cancer (fresh frozen)

10x Genomics Atera whole-transcriptome in situ gene expression of a fresh-frozen section of human infiltrating ductal carcinoma: 485,985 cells over 18,049 genes, with cell and nucleus outlines, transcripts, four morphology stains, a UMAP, and Azimuth cell type annotations. Stored as a SpatialData Zarr store.

## Data source
Dataset: "Fresh Frozen Human Breast Cancer, Atera In Situ Gene Expression Dataset by Atera Onboard Analysis v1.1.1", 10x Genomics (2026, November 5). https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer
- Files downloaded by this pipeline:
  - `https://s3-us-west-2.amazonaws.com/10x.files/samples/atera/1.1.1/Atera_v1_WTA_S4C_Breast_Cancer_FF/Atera_v1_WTA_S4C_Breast_Cancer_FF_outs.zip` (89.3 GB): the unchanged 10x output zip.

## Processing
`src/to_spatialdata.py` (adapted from `../spatialdata-atera-kidney`) reads the bundle with the unreleased spatialdata-io Atera reader, stores X as CSC, and adds morton-sorted transcripts (quality value ≥ 20). Since the clustering and annotation column names differ between Atera Onboard Analysis versions, it also writes standardized `obs/cell_type` (finest Azimuth annotation) and `obs/cluster` columns, which the Vitessce configuration uses.

Not tested end to end: written from the zip's file listing only.

## Data sharing policy
CC BY 4.0
