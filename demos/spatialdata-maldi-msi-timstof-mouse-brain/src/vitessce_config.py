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


DESCRIPTION_MD = (
    "This dataset contains MALDI mass spectrometry imaging of a sagittal mouse brain section, acquired on a Bruker timsTOF fleX. "
    "The data are described in Visvikis et al., bioRxiv 2026 ([doi.org/10.64898/2026.01.26.700792](https://doi.org/10.64898/2026.01.26.700792))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="MALDI-MSI sagittal mouse brain (Bruker timsTOF)",
        description=(
            "MALDI mass spectrometry imaging from Zenodo 10.5281/zenodo.18326569, converted with Thyra, "
            "with the 100 most intense peaks of the average spectrum and k-means clusters of pixels"
        ),
    )
    wrapper = SpatialDataWrapper(
        sdata_url=f"{BASE_URL}/maldi_msi_mouse_brain.spatialdata.zarr",
        # The aligned optical image if Thyra provides one, otherwise the TIC image.
        image_path="images/background_image",
        table_path="tables/msi_peaks",
        obs_feature_matrix_path="tables/msi_peaks/X",
        # MSI pixels, rasterized to a Labels element.
        obs_segmentations_path="labels/pixel_labels",
        obs_set_paths=["tables/msi_peaks/obs/kmeans"],
        obs_set_names=["K-means clusters"],
        coordinate_system="global",
        coordination_values={"obsType": "pixel", "featureType": "peak", "featureValueType": "intensity"},
    )
    dataset = vc.add_dataset(name="MALDI-MSI").add_object(wrapper)

    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    obs_sets = vc.add_view("obsSets", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    obs_type, feature_type, feature_value_type, obs_color_encoding = vc.add_coordination(
        "obsType", "featureType", "featureValueType", "obsColorEncoding",
    )
    obs_type.set_value("pixel")
    feature_type.set_value("peak")
    feature_value_type.set_value("intensity")
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([spatial, layer_controller], {
        "obsType": obs_type,
        "featureType": feature_type,
        "featureValueType": feature_value_type,
    }, meta=False)
    vc.link_views_by_dict([feature_list, obs_sets], {
        "obsType": obs_type,
        "featureType": feature_type,
        "featureValueType": feature_value_type,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)

    vc.link_views_by_dict([spatial, layer_controller], {
        "imageLayer": CL([{}]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))
    # The pixel labels share obsType, feature, and color encoding scopes with the other views.
    vc.link_views_by_dict([spatial, layer_controller], {
        "segmentationLayer": CL([{
            "segmentationChannel": CL([{
                "obsType": obs_type,
                "featureType": feature_type,
                "featureValueType": feature_value_type,
                "spatialChannelOpacity": 0.75,
                "obsColorEncoding": obs_color_encoding,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "obsSegmentations"))

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            feature_list,
            obs_sets,
            description,
            split=[3, 3, 4, 2],
        ),
        split=[8, 4],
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
