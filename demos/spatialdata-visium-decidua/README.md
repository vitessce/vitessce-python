# Visium human first-trimester decidua (GSM9080376)

10x Genomics Visium section of human first-trimester decidua basalis invaded by extravillous trophoblasts (871 spots, 36,601 genes), with its H&E image, stored as a SpatialData Zarr store.

## Data source
Dataset: GEO sample [GSM9080376](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9080376) (Space Ranger sample 148071).
- Files downloaded by this pipeline (GEO supplementary files, ~19 MB in total): `https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9080nnn/GSM9080376/suppl/GSM9080376_148071_{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz,tissue_positions_list.csv.gz,scalefactors_json.json.gz,tissue_hires_image.png.gz}`
- Publication: Moser G, et al. "Remodeling lesions locate at sites of strong extravillous trophoblast invasion and are associated with neutrophil presence in the human first-trimester decidua." *Human Reproduction* (2026). [doi:10.1093/humrep/deag078](https://doi.org/10.1093/humrep/deag078)

## Processing
`src/to_spatialdata.py` builds the spot circles from the tissue positions and scale factors, places the hires image in full-resolution pixel coordinates, log-normalizes the counts, and computes the top 500 highly variable genes, Leiden clusters, and a UMAP (GEO has no annotations for this sample).

## Data sharing policy
NCBI GEO places no restrictions on the use of its data (https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html); please cite the publication.
