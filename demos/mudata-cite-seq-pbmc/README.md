# 10x Flex v2 PBMC CITE-seq (TotalSeq-C)

Paired gene expression and cell surface protein (antibody-derived tag) profiling of about 12k human PBMCs. The cells come from four probe-barcoded samples, stained with the TotalSeq-C Human Universal Cocktail v2.0 and profiled with 10x GEM-X Flex v2.

## Data source
Dataset: "Human PBMCs labeled with cell surface antibodies using TotalSeq™-C Human Universal Cocktail v2.0" (Flex, `cellranger multi`, Cell Ranger 10.0.0, published 2026-05-27), provided by 10x Genomics. https://www.10xgenomics.com/datasets/Flexv2_16k_Human_PBMCs_TotalseqC_4plex
- Files downloaded by this pipeline:
  - `https://cf.10xgenomics.com/samples/cell-exp/10.0.0/16k_Human_PBMCs_TotalseqC_4plex_Multiplex/16k_Human_PBMCs_TotalseqC_4plex_Multiplex_filtered_feature_bc_matrix.h5` (~62 MB). This is the "Multiplex" filtered feature-barcode matrix with the called cells of all four samples.
- Publication: none is associated with this dataset. 


## Data sharing policy
CC BY 4.0

## Processing

The Broad Institute Celldega project publishes a pre-built MuData file of the same data on [Hugging Face](https://huggingface.co/datasets/broadinstitute/Celldega_Supporting_Data/blob/main/Flex_16k_PBMC_CITE-seq/Flex_16k_PBMC_CITE-seq.h5mu). Its [pre-processing notebook](https://huggingface.co/datasets/broadinstitute/Celldega_Supporting_Data/blob/main/Flex_16k_PBMC_CITE-seq/Flex_16k_PBMC_CITE-seq_Pre-process.ipynb) was used as a reference for the RNA/protein split and the probe-barcode-to-sample mapping here.
