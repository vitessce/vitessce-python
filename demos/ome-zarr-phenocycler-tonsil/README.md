# PhenoCycler-Fusion human tonsil, 19-plex (S-BIAD2491)

Akoya PhenoCycler-Fusion whole-slide scan of two FFPE human tonsil sections, stained with fresh (top) and lyophilized (bottom) antibodies, with 18 markers and DAPI, converted from QPTIFF to a multiscale OME-Zarr image. The dataset is an image alone, so it is stored as OME-Zarr (see `../spatialdata-phenocycler-tonsil` for a segmented and annotated field of view from the same study).

## Data source
Dataset: BioImage Archive [S-BIAD2491](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD2491), lyophilization test (Figure S2).
- Files downloaded by this pipeline:
  - `https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/491/S-BIAD2491/Files/LyophilizationTest_FigS2/100124_fresh_lyo_Pap_noOT2_Slide1.er.qptiff` (13 GB)
- Publication: Lee JL, et al. "Large-scale quantitative assessment of tissue preparation and staining conditions for robust multiplexed imaging of FFPE tissue samples." BioImage Archive (2025). [doi:10.6019/S-BIAD2491](https://doi.org/10.6019/S-BIAD2491)

## Processing
`src/qptiff_to_ome_zarr.py` reads the QPTIFF pyramid with tifffile (marker names from each page's ImageDescription XML, pixel size from the TIFF resolution tags) and writes each power-of-2 pyramid level as an OME-Zarr level.

Not tested end to end: written from the file metadata only.

## Data sharing policy
CC BY 4.0
