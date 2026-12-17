# Xenium human caudate nucleus, SEA-AD donor H19.33.004

10x Genomics Xenium (464-gene human brain panel) section of the caudate nucleus from SEA-AD donor H19.33.004 (female, 80 at death; no dementia, Braak IV, not AD; section 1417642340): 35,928 cells with their outlines, ~22 million transcripts, the morphology image, and MapMyCells cell type mappings at three levels (neighborhood, subclass, supertype). Stored as a SpatialData Zarr store.

## Data source
Dataset: Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD), Registry of Open Data on AWS: https://registry.opendata.aws/allen-sea-ad-atlas/
- Files downloaded by this pipeline: the elements `images/morphology_focus`, `shapes/cell_boundaries`, `points/transcripts`, and `tables/mapped_table` of the SpatialData store `s3://sea-ad-spatial-transcriptomics/caudate_nucleus/H19.33.004/1417642340/combined_spatialdata_zarr` (anonymous access with the AWS CLI).
- The bucket has 30 distinct caudate sections from 10 donors (not AD, low ADNC, high ADNC); change `DONOR` and `SECTION` in the Snakefile (and the file names in `config.yml` and `src/vitessce_config.py`) to process another.
- Publication: Gabitto MI, Travaglini KJ, Rachleff VM, et al. "Integrated multimodal cell atlas of Alzheimer's disease." *Nature Neuroscience* 27, 2366–2383 (2024). [doi:10.1038/s41593-024-01774-5](https://doi.org/10.1038/s41593-024-01774-5)

## Processing
`src/process_spatialdata.py` makes the table (`mapped_table`, which annotates `cell_circles` in the source) annotate `shapes/cell_boundaries`, makes the MapMyCells name columns categorical, stores X as CSC, and morton-sorts the transcripts.

Not tested end to end: written from the store's Zarr metadata only.

## Data sharing policy
Allen Institute Terms of Use: https://alleninstitute.org/terms-of-use/
