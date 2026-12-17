# MERSCOPE mouse brain receptor map (slice 2, replicate 1)

Vizgen MERSCOPE (MERFISH) data of a coronal mouse brain slice, profiled with a 483-gene panel.

## Data source
Dataset: MERFISH Mouse Brain Receptor Map, provided by Vizgen as part of its data release program. It covers 3 coronal slices x 3 biological replicates. This demo uses Slice 2, Replicate 1. https://info.vizgen.com/mouse-brain-map
- Files downloaded by this pipeline, read from the Google Cloud Storage bucket `vizgen-mouse-brain-map` (no login):
  - https://storage.googleapis.com/vizgen-mouse-brain-map/BrainReceptorShowcase/Slice2/Replicate1/cell_by_gene.csv
  - https://storage.googleapis.com/vizgen-mouse-brain-map/BrainReceptorShowcase/Slice2/Replicate1/cell_metadata.csv
  - https://storage.googleapis.com/vizgen-mouse-brain-map/BrainReceptorShowcase/Slice2/Replicate1/detected_transcripts.csv (3.2 GB)
  - https://storage.googleapis.com/vizgen-mouse-brain-map/BrainReceptorShowcase/Slice2/Replicate1/images/micron_to_mosaic_pixel_transform.csv
  - https://storage.googleapis.com/vizgen-mouse-brain-map/BrainReceptorShowcase/Slice2/Replicate1/images/mosaic_DAPI_z3.tif (12.4 GB)
  - https://storage.googleapis.com/vizgen-mouse-brain-map/BrainReceptorShowcase/Slice2/Replicate1/images/mosaic_polyT_z3.tif (12.4 GB)
  - All per-FOV cell boundary HDF5 files under `BrainReceptorShowcase/Slice2/Replicate1/cell_boundaries/`, listed through the GCS JSON API (`https://storage.googleapis.com/storage/v1/b/vizgen-mouse-brain-map/o?prefix=...`)
- Publication: "Vizgen Data Release V1.0. May 2021".
