# Xenium Prime 5K healthy human lung, bronchi (S-BIAD3797)

10x Genomics Xenium Prime 5K data of an FFPE section of healthy human lung bronchi from organ donor 640C (section `GSK_A61LNG3FFPE1S14_X`), with cell outlines, transcripts, and a maximum intensity projection of the DAPI z-stack, stored as a SpatialData Zarr store.

## Data source
Dataset: BioImage Archive [S-BIAD3797](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD3797).
- Files downloaded by this pipeline (from `https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/797/S-BIAD3797/Files/gsk_xenium/`, roughly 16 GB): `GSK_A61LNG3FFPE1S14_X_{cells.parquet,cell_boundaries.parquet,transcripts.parquet,cell_feature_matrix.h5,morphology.ome.tif}`
- The deposit has 16 sections (7 bronchi, 9 parenchyma) from 9 donors; change `SECTION` in the Snakefile (and the file names in `config.yml` and `src/vitessce_config.py`) to process another.
- Publication: Wilbrey-Clark A, Polanski K, Teichmann SA. "Xenium prime on healthy human lung samples." BioImage Archive (2026). [doi:10.6019/S-BIAD3797](https://doi.org/10.6019/S-BIAD3797)

## Processing
The deposit has no `experiment.xenium` or `morphology_focus/`, so spatialdata-io's Xenium reader cannot read it. `src/to_spatialdata.py` builds the elements directly: a DAPI maximum intensity projection (scaled to micrometers), the cell boundary polygons, a cell-by-gene table (log-normalized, with Leiden clusters and a UMAP), and morton-sorted transcripts (quality value ≥ 20).

Not tested end to end: written from the file listing only.

## Data sharing policy
CC BY 4.0
