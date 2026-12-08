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
SDATA_URL = f"{BASE_URL}/cosmx_nsclc_lung9_rep1.spatialdata.zarr"


DESCRIPTION_MD = (
    "This dataset contains in situ imaging of a 960-gene RNA panel in an FFPE human non-small-cell lung cancer section, profiled with the Bruker (NanoString) CosMx Spatial Molecular Imager. "
    "The data are described in He et al., Nature Biotechnology 2022 ([doi.org/10.1038/s41587-022-01483-z](https://doi.org/10.1038/s41587-022-01483-z))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="CosMx SMI NSCLC (Lung9_Rep1)",
        description=(
            "NanoString CosMx non-small-cell lung cancer FFPE dataset (He et al. 2022), section Lung9_Rep1: "
            "stitched CellComposite image, cell segmentation masks, Leiden clusters, and morton-sorted transcripts"
        ),
    )
    cells = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        image_path="images/composite",
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        obs_segmentations_path="labels/cell_labels",
        region="cell_labels",
        obs_set_paths=["tables/table/obs/leiden", "tables/table/obs/fov"],
        obs_set_names=["Leiden", "FOV"],
        coordinate_system="global",
        coordination_values={"obsType": "cell"},
    )
    points = SpatialDataWrapper(
        sdata_url=SDATA_URL,
        table_path="tables/table",
        obs_feature_matrix_path="tables/table/X",
        # The transcripts are morton-sorted in place by src/convert_to_spatialdata.py.
        obs_points_path="points/transcripts",
        coordinate_system="global",
        coordination_values={"obsType": "point", "featureType": "gene"},
    )
    dataset = vc.add_dataset(name="CosMx").add_object(cells).add_object(points)

    spatial = vc.add_view("spatialBeta", dataset=dataset)

    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset).set_props(layerPerFeatureForPoints=True)
    feature_list = vc.add_view("featureList", dataset=dataset).set_props(enableMultiSelect=True, requireShiftForMultiSelect=False)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    # The cell segmentations, feature list, and cell sets share one color encoding.
    [obs_color_encoding] = vc.add_coordination("obsColorEncoding")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([feature_list, obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{
            "photometricInterpretation": "RGB",
            "spatialLayerOpacity": 1.0,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "segmentationChannel": CL([{
                "obsType": "cell",
                "obsColorEncoding": obs_color_encoding,
                "spatialChannelOpacity": 0.5,
                "spatialSegmentationFilled": False,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))
    # The transcripts layer is hidden initially.
    vc.link_views_by_dict([spatial, layer_controller], {
        "pointLayer": CL([{
            "obsType": "point",
            "spatialLayerVisible": False,
            # TODO: by default, make the unselected points lower opacity,
            # make the overall point layer higher opacity (1.0),
            # and ensure the point color encoding is Random color per feature
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsPoints"))
    vc.link_views_by_dict([spatial, layer_controller, feature_list, obs_sets], {"obsType": "cell"}, meta=False)

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            feature_list,
            obs_sets,
            description,
            split=[3, 3, 4, 2],
        ),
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
