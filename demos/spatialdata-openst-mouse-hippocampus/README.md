# Open-ST adult mouse hippocampus (Schott et al. 2024)

Open-ST is a sequencing-based spatial transcriptomics method with 0.6 µm capture spots. It aggregates transcripts into cells using a segmentation of a paired H&E image. This demo uses the Open-ST example dataset of an adult mouse hippocampus section: the "by cell" h5ad that the Open-ST tutorial produces, which also stores the aligned H&E image and its segmentation mask in `uns/spatial`. The data is converted to a SpatialData object.

## Data source
- Open-ST example datasets: https://github.com/rajewsky-lab/openst/blob/main/docs/examples/datasets.md
  - File downloaded by this pipeline: `http://bimsbstatic.mdc-berlin.de/rajewsky/openst-public-data/adult_mouse_by_cell.h5ad.tar.gz` (683 MB, MD5 `c837f3184d25fb4842a0e27bde1b3941`). It is listed on the datasets page as `adult_mouse_hippocampus_by_cell.h5ad.tar.gz`.
  - Tutorial that produces this file: https://rajewsky-lab.github.io/openst/latest/examples/adult_mouse/
  - Pixel size (1 pixel = 0.345 µm): https://rajewsky-lab.github.io/openst/latest/examples/adult_mouse/pairwise_alignment/
- Processed data in GEO: [GSE251926](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251926). Raw reads in SRA: PRJNA1055947.
- Publication: Schott, M. et al. "Open-ST: High-resolution spatial transcriptomics in 3D." *Cell* 187, 3953–3972 (2024). https://doi.org/10.1016/j.cell.2024.05.055
