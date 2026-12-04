# /// script
# requires-python = ">=3.12,<3.14"
# dependencies = [
#   "opendvp==0.8.0",
#   "spatialdata==0.8.0",
#   "anndata==0.13.4",
#   "scanpy",
#   "igraph",
#   "leidenalg",
#   "geopandas",
#   "tifffile",
#   "dask",
#   "numpy",
#   "pandas",
# ]
# ///
"""Convert the openDVP tutorial dataset to a SpatialData store.

The openDVP tutorial dataset (Zenodo 10.5281/zenodo.15830141) is a subset of a triple-negative
breast cancer (TNBC) sample (TD_15_TNBC_subset) processed with Deep Visual Proteomics (DVP):
a multiplexed immunofluorescence (mIF) image, its cell segmentation, per-cell marker
quantification, and the laser microdissection (LMD) regions that were cut out for
mass-spectrometry proteomics, with the DIA-NN protein matrix of those regions.

The cell table is processed with openDVP's own functions, following its tutorials:
- dvp.io.quant_to_adata: quant.csv to AnnData (CellID made 1-based to match the mask labels),
- dvp.tl.filter_by_annotation: flag cells inside the manual artefact annotations,
- dvp.pp.scimap_rescale + dvp.tl.scimap_phenotype: gate-based rescaling and phenotyping
  with the provided gates.csv and celltype_matrix.csv.
We also compute a UMAP and Leiden clusters from the (non-background, non-DAPI) markers.

The proteomics table is processed with dvp.io.DIANN_to_adata, log2-transformed,
filtered to proteins with >= 70% valid values (dvp.tl.filter_features_byNaNs),
and imputed (dvp.tl.impute_gaussian).

Output elements (all in the "global" coordinate system, in microns; the image is 1 um/pixel):
- images/image: 15-channel mIF image (multiscale).
- labels/cell_labels: cell segmentation mask (multiscale), annotated by tables/table.
- shapes/lmd_regions: LMD collection polygons, annotated by tables/proteomics
  (several polygons are pooled into one proteomics sample, so each polygon row
  repeats its sample's protein values).
- shapes/artefacts: manual artefact annotation polygons, annotated by tables/artefact_annotations.
"""
import argparse
from pathlib import Path

import anndata as ad
import dask.array as da
import geopandas as gpd
import numpy as np
import opendvp as dvp
import pandas as pd
import scanpy as sc
import tifffile
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, Labels2DModel, ShapesModel, TableModel
from spatialdata.transformations import Identity

SAMPLE_ID = "TD_15_TNBC_subset"
# Channels that are not used for the UMAP / Leiden clustering.
NON_BIOLOGICAL_MARKERS = {"750_bg", "647_bg", "555_bg", "488_bg", "DAPI_bg", "DAPI_1", "DAPI_2"}
SCALE_FACTORS = [2, 2, 2, 2]


def classification_name(value):
    """QuPath GeoJSON features store the class as {"name": ..., "color": ...}."""
    if isinstance(value, dict):
        return value.get("name")
    if isinstance(value, str):
        import json
        try:
            return json.loads(value).get("name")
        except (ValueError, AttributeError):
            return value
    return None


def read_qupath_geojson(path):
    gdf = gpd.read_file(path)
    gdf["class_name"] = [classification_name(v) for v in gdf["classification"]]
    gdf = gdf[["class_name", "geometry"]].reset_index(drop=True)
    gdf.index = gdf.index.astype(str)
    return gdf


def make_cell_table(data_dir, cell_ids_in_mask):
    adata = dvp.io.quant_to_adata(data_dir / "quantification" / "quant.csv")
    adata.var_names = [v.removeprefix("mean_") for v in adata.var_names]
    adata = dvp.tl.filter_by_annotation(adata, str(data_dir / "manual_artefact_annotations" / "artefacts.geojson"))

    gates = dvp.io.import_thresholds(data_dir / "phenotyping" / "gates.csv", sample_id=SAMPLE_ID)
    gates["markers"] = gates["markers"].str.removeprefix("mean_")
    adata.obs["imageid"] = SAMPLE_ID
    raw = adata.X.copy()
    adata = dvp.pp.scimap_rescale(adata, gate=gates, log=True, imageid="imageid", verbose=False)
    phenotypes = pd.read_csv(data_dir / "phenotyping" / "celltype_matrix.csv")
    adata = dvp.tl.scimap_phenotype(adata, phenotypes, label="phenotype", imageid="imageid", verbose=False)

    obs = pd.DataFrame(index=adata.obs_names.astype(str))
    obs["cell_id"] = adata.obs["CellID"].astype(np.int64).to_numpy()
    obs["phenotype"] = pd.Categorical(adata.obs["phenotype"].astype(str).to_numpy())
    obs["artefact"] = pd.Categorical(adata.obs["annotation"].astype(str).to_numpy())
    for col in ["Area", "Eccentricity", "Solidity"]:
        obs[col.lower()] = adata.obs[col].astype(np.float32).to_numpy()

    table = ad.AnnData(
        # Gate-rescaled intensities (0-1; values above 0.5 are positive), from scimap_rescale.
        X=np.asarray(adata.X, dtype=np.float32),
        obs=obs,
        var=pd.DataFrame(index=pd.Index(adata.var_names.astype(str))),
        layers={"mean_intensity": np.asarray(raw, dtype=np.float32)},
        obsm={"spatial": adata.obs[["X_centroid", "Y_centroid"]].to_numpy(dtype=np.float32)},
    )

    # UMAP and Leiden from the arcsinh-transformed, z-scored biological markers.
    markers = [v for v in table.var_names if v not in NON_BIOLOGICAL_MARKERS]
    embed = ad.AnnData(X=np.arcsinh(table[:, markers].layers["mean_intensity"] / 5.0), obs=pd.DataFrame(index=table.obs_names))
    sc.pp.scale(embed, max_value=10)
    sc.pp.neighbors(embed, n_neighbors=15, use_rep="X", random_state=0)
    sc.tl.umap(embed, random_state=0)
    sc.tl.leiden(embed, resolution=0.5, flavor="igraph", n_iterations=2, random_state=0)
    table.obsm["X_umap"] = embed.obsm["X_umap"].astype(np.float32)
    table.obs["leiden"] = embed.obs["leiden"].astype("category")

    missing = set(table.obs["cell_id"]) - cell_ids_in_mask
    assert not missing, f"{len(missing)} cells are not in the segmentation mask"
    table.obs["region"] = pd.Categorical(["cell_labels"] * table.n_obs)
    return TableModel.parse(table, region="cell_labels", region_key="region", instance_key="cell_id")


def make_proteomics_table(data_dir, lmd_regions):
    prot = dvp.io.DIANN_to_adata(
        str(data_dir / "proteomics" / "DIANN_pg_matrix.csv"),
        metadata_path=str(data_dir / "proteomics" / "DIANN_metadata.csv"),
        metadata_sep=";",
    )
    prot.X = np.log2(np.asarray(prot.X, dtype=np.float64))
    prot = dvp.tl.filter_features_byNaNs(prot, threshold=0.7)
    prot = dvp.tl.impute_gaussian(prot)
    prot.obs_names = prot.obs["QuPath_class"].astype(str).to_numpy()
    prot.var_names_make_unique()

    # One row per LMD polygon, with the values of the proteomics sample that the polygon was pooled into.
    samples = lmd_regions["class_name"].to_numpy()
    unknown = set(samples) - set(prot.obs_names)
    assert not unknown, f"LMD polygons without a proteomics sample: {unknown}"
    X = np.asarray(prot[samples].X, dtype=np.float32)
    obs = pd.DataFrame(index=lmd_regions.index.astype(str))
    obs["lmd_region_id"] = lmd_regions.index.astype(str).to_numpy()
    obs["sample"] = pd.Categorical(samples)
    obs["recurrent_cellular_neighborhood"] = pd.Categorical(prot.obs.loc[samples, "RCN_long"].astype(str).to_numpy())
    obs["proteins_identified"] = prot.obs.loc[samples, "Proteins.Identified"].astype(np.int64).to_numpy()
    var = pd.DataFrame(index=pd.Index(prot.var_names.astype(str)))
    var["protein_group"] = prot.var["Protein.Group"].astype(str).to_numpy()
    var["description"] = prot.var["First.Protein.Description"].astype(str).to_numpy()
    table = ad.AnnData(X=X, obs=obs, var=var)
    table.obs["region"] = pd.Categorical(["lmd_regions"] * table.n_obs)
    return TableModel.parse(table, region="lmd_regions", region_key="region", instance_key="lmd_region_id")


def make_artefacts_table(artefacts):
    obs = pd.DataFrame(index=artefacts.index.astype(str))
    obs["artefact_id"] = artefacts.index.astype(str).to_numpy()
    obs["artefact_class"] = pd.Categorical(artefacts["class_name"].astype(str).to_numpy())
    obs["region"] = pd.Categorical(["artefacts"] * len(obs))
    table = ad.AnnData(obs=obs)
    return TableModel.parse(table, region="artefacts", region_key="region", instance_key="artefact_id")


def convert(data_dir, output_path):
    data_dir = Path(data_dir)
    identity = {"global": Identity()}

    with tifffile.TiffFile(data_dir / "image" / "mIF.ome.tif") as tif:
        image = tif.asarray()  # (c, y, x) uint8, ~1 GB
    # The OME-XML has generic channel names; the channels are in the same order as the quant.csv markers.
    quant_columns = pd.read_csv(data_dir / "quantification" / "quant.csv", nrows=0).columns
    channel_names = [c.removeprefix("mean_") for c in quant_columns if c.startswith("mean_")]
    assert len(channel_names) == image.shape[0], (channel_names, image.shape)

    mask = tifffile.imread(data_dir / "segmentation" / "segmentation_mask.tif").astype(np.uint32)
    assert mask.shape == image.shape[1:], (mask.shape, image.shape)
    cell_ids_in_mask = set(np.unique(mask).tolist()) - {0}

    lmd_regions = read_qupath_geojson(data_dir / "proteomics" / "collection_shapes.geojson")
    artefacts = read_qupath_geojson(data_dir / "manual_artefact_annotations" / "artefacts.geojson")

    sdata = SpatialData(
        images={
            "image": Image2DModel.parse(
                da.from_array(image, chunks=(1, 1024, 1024)), dims=("c", "y", "x"), c_coords=channel_names,
                scale_factors=SCALE_FACTORS, chunks=(1, 1024, 1024), transformations=identity,
            ),
        },
        labels={
            "cell_labels": Labels2DModel.parse(
                da.from_array(mask, chunks=(1024, 1024)), dims=("y", "x"),
                scale_factors=SCALE_FACTORS, chunks=(1024, 1024), transformations=identity,
            ),
        },
        shapes={
            "lmd_regions": ShapesModel.parse(lmd_regions[["geometry"]], transformations=identity),
            "artefacts": ShapesModel.parse(artefacts[["geometry"]], transformations=identity),
        },
        tables={
            "table": make_cell_table(data_dir, cell_ids_in_mask),
            "proteomics": make_proteomics_table(data_dir, lmd_regions),
            "artefact_annotations": make_artefacts_table(artefacts),
        },
    )
    sdata.write(output_path, overwrite=True)
    print(sdata)
    for key, table in sdata.tables.items():
        print(key, table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Extracted openDVP tutorial `data` directory")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output SpatialData .zarr store")
    args = parser.parse_args()
    convert(args.input, args.output)
