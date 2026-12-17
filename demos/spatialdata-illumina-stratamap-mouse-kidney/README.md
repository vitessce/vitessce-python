# Illumina StrataMap Spatial Transcriptome mouse kidney

Illumina StrataMap Spatial Transcriptome data of a normal fresh-frozen mouse kidney section (8-week-old male C57BL/6, 10 µm, H&E stained), processed with DRAGEN Spatial Transcriptome.

## Data source
Dataset: "Spatial transcriptomics demo data set" (StrataMap Spatial Transcriptome, mouse kidney), provided by Illumina. https://www.illumina.com/techniques/multiomics/demo-datasets/spatial-transcriptomics-demo-dataset.html
- Files downloaded by this pipeline: none. You must download the data manually (see below).
- Expected inputs: one DRAGEN StrataMap per-sample results folder, placed at `data/raw/stratamap_results/<SAMPLE_ID>/` (with `SAMPLE_ID` set in the `Snakefile`, default `mouse_kidney`). The folder must contain:
  - `<SAMPLE_ID>_cell_binned/{matrix.mtx.gz,features.tsv.gz,barcodes.tsv.gz}`
  - `<SAMPLE_ID>_Expanded_5um_cell_contour_coords.csv`
  - `<SAMPLE_ID>.ome.tiff` (`*_registered.ome.tiff` is also accepted)

  The file layout follows the [DRAGEN StrataMap results folder documentation](https://help.bioinsight.illumina.com/dragen-stratamap/dragen-stratamap/outputs/results-folder).
