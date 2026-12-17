# 10x Chromium human fetal lung T, NK and ILC cells (CELLxGENE)

10x Genomics Chromium Single Cell 5' (v1) RNA-seq of 4,778 T, NK and innate lymphoid cells from human fetal lung, with 16 annotated cell types and a UMAP, stored as AnnData-Zarr.

## Data source
Dataset: "T, NK and ILC cells" subset of the human fetal lung cell atlas, CELLxGENE Discover dataset `62315937-e268-4fa5-a032-8f7d776f3a3f` (collection https://cellxgene.cziscience.com/collections/2d2e2acd-dade-489f-a2da-6c11aa654028).
- Files downloaded by this pipeline:
  - `https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2025-11-08/h5ads/62315937-e268-4fa5-a032-8f7d776f3a3f.h5ad` (~48 MB; CELLxGENE Census release 2025-11-08, no login)
- Publication: He P, Lim K, Sun D, et al. "A human fetal lung cell atlas uncovers proximal-distal gradients of differentiation and key regulators of epithelial fates." *Cell* 185(25), 4841–4860 (2022). [doi:10.1016/j.cell.2022.11.005](https://doi.org/10.1016/j.cell.2022.11.005)

## Processing
`src/process_h5ad.py` switches the var index to gene symbols, keeps the raw counts as `layers/counts`, marks the top 5 marker genes of each annotated cell type (`var/is_marker`, for the initial heatmap genes), and stores X (log-normalized, as published) as CSC.

## Data sharing policy
CC BY 4.0
