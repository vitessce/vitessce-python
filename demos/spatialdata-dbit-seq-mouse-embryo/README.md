# DBiT-seq E10 mouse embryo, mRNA + protein (Liu et al., 2020)

DBiT-seq (Deterministic Barcoding in Tissue) of an embryonic day 10 mouse embryo section with 50 µm pixels, co-profiling the whole transcriptome and 22 proteins (antibody-derived tags).

## Data source
- Dataset: GEO series [GSE137986](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137986), "High spatial resolution multi-omics atlas sequencing of mouse embryos", provided by NCBI GEO. Samples used:
  - [GSM4189613](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4189613) (`0702cL`): mRNA counts (pixels x genes) and the tissue image.
  - [GSM4202307](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4202307) (`0702aL`): protein (ADT) counts of the same section.
- Files downloaded by this pipeline:
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4189nnn/GSM4189613/suppl/GSM4189613_0702cL.tsv.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4189nnn/GSM4189613/suppl/GSM4189613_0702cL-50um-e10.png.gz`
  - `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4202nnn/GSM4202307/suppl/GSM4202307_0702aL.tsv.gz`
- Publication: Liu Y, Yang M, Deng Y, Su G, et al. "High-Spatial-Resolution Multi-Omics Sequencing via Deterministic Barcoding in Tissue." *Cell* 183(6):1665–1681.e18 (2020). https://doi.org/10.1016/j.cell.2020.10.026
