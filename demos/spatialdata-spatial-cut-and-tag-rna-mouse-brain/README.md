# Spatial CUT&Tag-RNA-seq of mouse brain, H3K27me3 (Zhang et al., 2023)

Spatial CUT&Tag-RNA-seq, a DBiT-based method, on a postnatal day 22 (P22) mouse brain section. It co-profiles the histone mark H3K27me3 and the transcriptome in the same 20 µm pixels (100 x 100 barcodes). 

## Data source
Dataset: GEO SuperSeries [GSE205055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205055), "Spatial epigenome-transcriptome co-profiling of mammalian tissues", provided by NCBI GEO. Samples used:
  - [GSM6704978](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6704978) ("MouseBrain, 20um, 100barcodes, H3K27me3", SubSeries GSE217091): CUT&Tag fragments (mm10). The antibody is H3K27me3 (Cell Signaling Technology, 9733).
  - [GSM6753044](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6753044) ("MouseBrain_20um_100barcodes_H3K27me3", SubSeries GSE218593): RNA count matrix (genes x pixels) and a Space Ranger-style `spatial/` folder.
- Files downloaded by this pipeline:
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6704nnn/GSM6704978/suppl/GSM6704978_MouseBrain_20um_100barcodes_H3K27me3_fragments.tsv.gz` (about 1.2 GB)
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6753nnn/GSM6753044/suppl/GSM6753044_MouseBrain_20um_100barcodes_H3K27me3_matrix.tsv.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6753nnn/GSM6753044/suppl/GSM6753044_MouseBrain_20um_100barcodes_H3K27me3_spatial.tar.gz`
- Publication: Zhang D, Deng Y, Kukanja P, Agirre E, et al. "Spatial epigenome–transcriptome co-profiling of mammalian tissues." *Nature* 616(7955):113–122 (2023). https://doi.org/10.1038/s41586-023-05795-1
