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
    ImageOmeZarrWrapper,
    CoordinationLevel as CL,
    get_initial_coordination_scope_prefix,
    hconcat,
    vconcat,
)

# OME-Zarr outputs are uploaded to GCS.
BASE_URL_GCP = "{{ base_url_gcp }}"


DESCRIPTION_MD = (
    "This dataset contains 3D light-sheet fluorescence microscopy (Zeiss Lightsheet Z.1) of cleared human spleen stained for Iba1, from the HuBMAP University of Florida TMC. "
    "HuBMAP is described in [HuBMAP Consortium, Nature 2019](https://doi.org/10.1038/s41586-019-1629-x) and [Turner et al., Nature Communications 2026](https://doi.org/10.1038/s41467-026-77835-z)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Light-sheet human spleen (HuBMAP HBM759.DQHR.327)",
        description=(
            "3D light-sheet fluorescence microscopy (Zeiss LightSheet Z.1) of cleared human spleen stained for Iba1, "
            "from HuBMAP (University of Florida TMC). Multiscale 3D OME-Zarr."
        ),
    )
    dataset = vc.add_dataset(name="Light-sheet human spleen (HuBMAP HBM759.DQHR.327)").add_object(ImageOmeZarrWrapper(
        img_url=f"{BASE_URL_GCP}/lightsheet_hubmap_spleen.ome.zarr",
    ))

    spatial = vc.add_view("spatialBeta", dataset=dataset).set_props(three=True, accelerated=True)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([spatial, layer_controller], {
        # Begin in 3D (volumetric) rendering mode.
        "spatialRenderingMode": "3D",
        "imageLayer": CL([{
            "photometricInterpretation": "BlackIsZero",
            "spatialLayerOpacity": 1.0,
            # null lets Vitessce choose a resolution level that fits the 3D texture budget.
            "spatialTargetResolution": None,
            "imageChannel": CL([{
                "spatialTargetC": 0,
                "spatialChannelColor": [255, 255, 255],
                # Contrast limits for the Iba1 channel.
                "spatialChannelWindow": [292, 1363],
                "spatialChannelVisible": True,
            }]),
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("A", "image"))

    vc.layout(hconcat(
        spatial,
        vconcat(
            layer_controller,
            description,
            split=[11, 1],
        ),
        split=[9, 3],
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
