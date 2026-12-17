# MIBI human maternal-fetal interface (HuBMAP HBM957.GCWC.626)

Ionpath MIBIscope (multiplexed ion beam imaging) image of human decidua basalis (uterus, maternal-fetal interface) from HuBMAP, with its cell segmentation and SPRM cell-by-marker table. The data is converted to a SpatialData store.

## Data source
Dataset: HuBMAP [HBM957.GCWC.626](https://portal.hubmapconsortium.org/browse/dataset/cdb49a41bf77bbdfe7f7b40b360e7f56) (uuid `cdb49a41bf77bbdfe7f7b40b360e7f56`), "MIBI [DeepCell + SPRM] data from the uterus of a 33.3-year-old unknown female", provided by the Stanford RTI. HuBMAP produced this dataset by running its DeepCell segmentation and [SPRM](https://github.com/hubmapconsortium/sprm) pipelines. The HuBMAP entity API lists no DOI for this processed dataset.
  - Raw (parent) dataset: [HBM574.RBCK.759](https://portal.hubmapconsortium.org/browse/dataset/8aabd9b3e3b03a19d47cf85f1af62d9e), DOI [10.35079/HBM574.RBCK.759](https://doi.org/10.35079/HBM574.RBCK.759). Its description reads: "high resolution, high dimensional images of the maternal-fetal interface in the first 20 weeks of pregnancy", mostly decidua basalis from archival FFPE tissue.
- Files downloaded by this pipeline:
  - `https://assets.hubmapconsortium.org/cdb49a41bf77bbdfe7f7b40b360e7f56/ometiff-pyramids/pipeline_output/expr/3D_image_stack_expr.ome.tif`
  - `https://assets.hubmapconsortium.org/cdb49a41bf77bbdfe7f7b40b360e7f56/ometiff-pyramids/pipeline_output/mask/3D_image_stack_mask.ome.tif`
  - `https://assets.hubmapconsortium.org/cdb49a41bf77bbdfe7f7b40b360e7f56/anndata-zarr/3D_image_stack_expr-anndata.zarr.zip`

- Publication (linked to the raw dataset in HuBMAP as publication HBM222.ZBCX.885): Greenbaum, S. et al. "A spatially resolved timeline of the human maternal–fetal interface." *Nature* 619, 595–605 (2023). https://doi.org/10.1038/s41586-023-06298-9
- HuBMAP consortium: HuBMAP Consortium. "The human body at cellular resolution: the NIH Human Biomolecular Atlas Program." *Nature* 574, 187–192 (2019). https://doi.org/10.1038/s41586-019-1629-x


## Data sharing policy
CC-BY 4.0
