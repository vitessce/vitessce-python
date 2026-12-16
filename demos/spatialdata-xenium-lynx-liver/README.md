# Xenium human liver NIH_F5, section 01 (LYNX)

10x Genomics Xenium (377-gene Multi-Tissue panel) serial section 01 of human liver sample NIH_F5 (52,808 cells with cell type annotations, cell outlines, transcripts, and the morphology image), from the LYNX study's seven serial sections, 5 µm apart. Stored as a SpatialData Zarr store, which keeps the source's `aligned` coordinate system (registered to section 04) alongside `global`.

## Data source
Dataset: Zenodo record [21110855](https://zenodo.org/records/21110855) (DOI [10.5281/zenodo.21110855](https://doi.org/10.5281/zenodo.21110855)).
- Files downloaded by this pipeline: `https://zenodo.org/api/records/21110855/files/data.zip/content` (`data.zip`, 21.5 GB), the record's only file, which holds every section. The pipeline extracts only `data/LYNX_liver_dataset/NIH_F5_3D/xenium/section_01/sdata.zarr`. That path comes from the record description; the archive listing has not been checked.
- Publication: Jin Y, et al. "LYNX: a deep generative model for linking spatial dynamics and cell interactions in multimodal spatial data." *bioRxiv* (2026). [doi:10.64898/2026.07.09.737574](https://doi.org/10.64898/2026.07.09.737574)

## Processing
`src/process_spatialdata.py` makes the table (which annotates `cell_circles` in the source) annotate `shapes/cell_boundaries`, makes `cell_type` categorical, stores X as CSC, and morton-sorts the transcripts.

Not tested end to end: written from the store's Zarr metadata only.

## Data sharing policy
CC BY-NC-ND 4.0. The NoDerivatives term may not permit redistributing a converted copy, so this demo is excluded from the default `all` target and the upload; check with the authors before publishing it.
