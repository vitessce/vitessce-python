# Spatial ATAC-RNA-seq of mouse brain (Zhang et al., 2023)

Spatial ATAC-RNA-seq, a DBiT-seq-based method that co-profiles chromatin accessibility and gene expression in the same 20 µm pixels (50 x 50 grid), on a postnatal day 21 (P21) mouse brain section.

## Data source
Dataset: GEO SuperSeries [GSE205055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205055), "Spatial epigenome-transcriptome co-profiling of mammalian tissues", provided by NCBI GEO. Samples used:
  - [GSM6204623](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6204623) (`MouseBrain_20um`, ATAC SubSeries GSE205052): ATAC fragments (mm10) and the Space Ranger-style `spatial/` folder.
  - [GSM6204636](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6204636) (`MouseBrain 20um`, RNA SubSeries GSE205054): RNA count matrix (genes x pixels).
- The gene annotation for ATAC gene activity comes from GENCODE mouse release M25 (GRCm38/mm10), basic annotation: https://www.gencodegenes.org/mouse/release_M25.html
- Files downloaded by this pipeline:
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6204nnn/GSM6204623/suppl/GSM6204623_MouseBrain_20um_fragments.tsv.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6204nnn/GSM6204623/suppl/GSM6204623_MouseBrain_20um_spatial.tar.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6204nnn/GSM6204636/suppl/GSM6204636_MouseBrain_20um_matrix.tsv.gz`
  - `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.basic.annotation.gtf.gz`
- Publication: Zhang D, Deng Y, Kukanja P, Agirre E, et al. "Spatial epigenome–transcriptome co-profiling of mammalian tissues." *Nature* 616(7955):113–122 (2023). https://doi.org/10.1038/s41586-023-05795-1


## Processing
The following MIT-licensed repo was used as a reference for the processing code here: https://github.com/MicTott/spatialscape-examples/tree/main/spatial-atac-rna-mouse-brain.
