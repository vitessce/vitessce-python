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

from vitessce import VitessceConfig, ImageOmeZarrWrapper, hconcat, vconcat

BASE_URL = "{{ base_url }}"


DESCRIPTION_MD = (
    "This dataset contains a whole-slide multiplexed immunofluorescence scan (18 markers and DAPI) of two FFPE human tonsil sections, "
    "stained with fresh (top) and lyophilized (bottom) antibodies, profiled with Akoya PhenoCycler-Fusion. "
    "The data are from [Lee et al., BioImage Archive S-BIAD2491](https://doi.org/10.6019/S-BIAD2491)."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="PhenoCycler-Fusion human tonsil, 19-plex (S-BIAD2491)",
        description="Fresh vs. lyophilized antibody staining of two FFPE tonsil sections",
    )
    dataset = vc.add_dataset(name="PhenoCycler tonsil").add_object(ImageOmeZarrWrapper(
        img_url=f"{BASE_URL}/phenocycler_tonsil_lyophilization.ome.zarr",
    ))
    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")
    vc.layout(hconcat(spatial, vconcat(layer_controller, description, split=[5, 1]), split=[8, 4]))
    return vc


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", type=str, required=True, help="Output vitessce.template.json")
    args = parser.parse_args()
    config = create_config().to_dict()
    with open(args.output, "w") as f:
        json.dump(config, f, indent=2)
        f.write("\n")
