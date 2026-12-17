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
SDATA_URL = f"{BASE_URL}/cosmx_synovium_run5654.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains in situ imaging of a 960-gene RNA panel in synovial tissue biopsies from a patient with active rheumatoid arthritis and a patient in remission, "
    "profiled with the Bruker (NanoString) CosMx Spatial Molecular Imager. "
    "The data are described in [MacDonald et al., Immunity 2024](https://doi.org/10.1016/j.immuni.2024.11.004) "
    "and were obtained from BioStudies ([S-BSST1483](https://www.ebi.ac.uk/biostudies/studies/S-BSST1483)). "
    "Leiden clusters were computed in the processing script."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="CosMx SMI human synovium, rheumatoid arthritis",
        description="MacDonald et al. 2024 (BioStudies S-BSST1483), run Run5654_399G0_32G77: cell outlines, Leiden clusters, and morton-sorted transcripts",
    )
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="shapes/cell_boundaries",
        obs_set_paths=["tables/table/obs/leiden", "tables/table/obs/condition", "tables/table/obs/patient", "tables/table/obs/fov"],
        obs_set_names=["Leiden", "Condition", "Patient", "FOV"],
        obs_embedding_paths=["tables/table/obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        coordinate_system="global",
        coordination_values={"obsType": "cell", "fileUid": "cells"},
    )
    points = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/table",
        obs_points_path="points/transcripts",
        coordinate_system="global",
        coordination_values={"obsType": "point", "featureType": "gene", "fileUid": "points"},
    )
    dataset = vc.add_dataset(name="CosMx synovium").add_object(cells).add_object(points)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True, requireShiftForMultiSelect=False)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "fileUid": "cells",
            "spatialLayerOpacity": 1.0,
            "spatialLayerVisible": True,
            "segmentationChannel": CL([{
                "obsType": "cell",
                "spatialChannelVisible": True,
                "spatialChannelOpacity": 0.75,
                "obsColorEncoding": "cellSetSelection",
                "spatialSegmentationFilled": True,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    # The transcripts layer is hidden initially.
    vc.link_views_by_dict([spatial, layer_controller], {
        "pointLayer": CL([{
            "fileUid": "points",
            "obsType": "point",
            "spatialLayerVisible": False,
            "obsColorEncoding": "geneSelection",
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsPoints"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets, scatterplot], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(layer_controller, feature_list, description, split=[5, 5, 1]),
        vconcat(obs_sets, scatterplot),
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
