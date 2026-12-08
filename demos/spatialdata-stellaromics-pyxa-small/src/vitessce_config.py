# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all]",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
"""Build the Vitessce configuration template for this demo.

Writes vitessce.template.json, in which file URLs contain the `{{ base_url }}`
Jinja2 placeholder that ../../fill_template.py later replaces.
"""
import argparse
import json

from vitessce import (
    VitessceConfig,
    SpatialDataWrapper,
    CoordinationLevel as CL,
    get_initial_coordination_scope_prefix,
    hconcat,
    vconcat,
)

BASE_URL = "{{ base_url }}"
SDATA_URL = f"{BASE_URL}/stellaromics_pyxa_small.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains 3D in situ spatial transcriptomics of mouse brain tissue, profiled with Stellaromics Pyxa."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Stellaromics Pyxa (small demo region, middle z-plane)",
        description=(
            "3D in situ transcriptomics from the Stellaromics/demo Hugging Face dataset (small/), "
            "read with the spatialdata-io pyxa reader and subset to the middle-most z-plane (shown in 2D), "
            "with Leiden clusters and morton-sorted transcripts"
        ),
    )
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/mosaic_image",
        table_path="tables/rna",
        obs_feature_matrix_path="tables/rna/X",
        obs_segmentations_path="shapes/cell_boundaries",
        obs_set_paths=["tables/rna/obs/leiden"],
        obs_set_names=["Leiden clusters"],
        obs_embedding_paths=["tables/rna/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "featureType": "gene"},
    )
    points = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/rna",
        obs_feature_matrix_path="tables/rna/X",
        obs_points_path="points/transcripts_with_morton_codes",
        coordinate_system="global",
        coordination_values={"obsType": "point", "featureType": "gene"},
    )
    dataset = vc.add_dataset(name="Stellaromics Pyxa").add_object(cells).add_object(points)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset).set_props(layerPerFeatureForPoints=True)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True, requireShiftForMultiSelect=False)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([scatterplot], {"embeddingType": "UMAP"}, meta=False)
    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "BlackIsZero",
            "spatialLayerOpacity": 1.0,
            # The image (one z-plane) has a single DAPI channel (uint8).
            "imageChannel": CL([{
                "spatialTargetC": 0,
                "spatialChannelColor": [255, 255, 255],
                "spatialChannelWindow": [0, 160],
                "spatialChannelVisible": True,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "segmentationChannel": CL([{
                "obsType": "cell",
                "spatialChannelOpacity": 0.5,
                "obsColorEncoding": "cellSetSelection",
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "pointLayer": CL([{
            "obsType": "point",
            # TODO: Random color per feature color encoding for points.
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsPoints"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, scatterplot], {
        "obsType": "cell",
    }, meta=False)
    vc.link_views_by_dict([feature_list, obs_sets, scatterplot], {"obsColorEncoding": "cellSetSelection"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            obs_sets,
        ),
        vconcat(
            feature_list,
            scatterplot,
            description,
            split=[6, 5, 1],
        ),
        split=[6, 3, 3],
    ))
    return vc


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", type=str, required=True, help="Output vitessce.template.json")
    args = parser.parse_args()
    config = create_config().to_dict()
    with open(args.output, "w") as f:
        json.dump(config, f, indent=2)
        f.write("\n")
