# openDVP tutorial dataset (TNBC, Deep Visual Proteomics)

Deep Visual Proteomics (DVP) pairs multiplexed imaging with laser microdissection (LMD) and mass-spectrometry proteomics. This demo uses the openDVP tutorial dataset: a multiplexed immunofluorescence (mIF) image of a triple-negative breast cancer (TNBC) subset, its cell segmentation and per-cell marker quantification, and the LMD regions that were collected for proteomics with their DIA-NN protein matrix. The data is converted to a SpatialData object.

## Data source
- Zenodo: Fritzsche, S. & Nimo, J. "openDVP tutorial dataset." https://doi.org/10.5281/zenodo.15830141
  - File downloaded by this pipeline: `https://zenodo.org/api/records/15830141/files/data.tar.gz/content` (133 MB, MD5 `a767c99a32ab0138e7d4ad3577e170c2`)
- openDVP: https://github.com/CosciaLab/openDVP (docs: https://coscialab.github.io/openDVP/). The dataset is the one returned by `opendvp.datasets.tutorial_data()`.
- DVP method: Mund, A. et al. "Deep Visual Proteomics defines single-cell identity and heterogeneity." *Nature Biotechnology* 40, 1231–1240 (2022). https://doi.org/10.1038/s41587-022-01302-5

## Data sharing policy
CC-BY 4.0
