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
    AnnDataWrapper,
    CoordinationLevel as CL,
    get_initial_coordination_scope_prefix,
    hconcat,
    vconcat,
)

BASE_URL = "{{ base_url }}"
# Bead radius, in the units of obsm/X_spatial (matches the diamonds drawn by src/convert_to_zarr.py).
SPOT_RADIUS = 10


DESCRIPTION_MD = (
    "This dataset contains spatial transcriptomics of healthy human kidney, profiled with Slide-seqV2. "
    "The data are described in Marshall et al., iScience 2022 ([doi.org/10.1016/j.isci.2022.104097](https://doi.org/10.1016/j.isci.2022.104097))."
)


def create_config():
    vc = VitessceConfig(
        schema_version="1.0.18",
        name="Marshall et al., 2022 iScience",
        description="Spatial transcriptomics (Slide-seqV2) in the healthy human kidney (Puck_200903_13)",
    )
    dataset = vc.add_dataset(name="marshall_2022", uid="marshall_2022").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/marshall_2022_iscience.h5ad.zarr",
        obs_feature_matrix_path="X",
        obs_embedding_paths=["obsm/X_umap"],
        obs_embedding_names=["UMAP"],
        obs_spots_path="obsm/X_spatial",
        obs_set_paths=["obs/cell_type"],
        obs_set_names=["Bead Type"],
        feature_labels_path="var/feature_name",
        coordination_values={
            "obsType": "bead",
            "featureType": "gene",
            "featureValueType": "expression",
        },
    ))

    obs_sets = vc.add_view("obsSets", dataset=dataset)
    obs_set_sizes = vc.add_view("obsSetSizes", dataset=dataset)
    scatterplot = vc.add_view("scatterplot", dataset=dataset, mapping="UMAP")
    spatial = vc.add_view("spatialBeta", dataset=dataset)
    layer_controller = vc.add_view("layerControllerBeta", dataset=dataset)
    feature_list = vc.add_view("featureList", dataset=dataset)
    description = vc.add_view("description", dataset=dataset).set_props(description=DESCRIPTION_MD, descriptionType="markdown")

    vc.link_views_by_dict([obs_sets, obs_set_sizes, scatterplot, spatial, layer_controller, feature_list], {
        "obsType": "bead",
    }, meta=False)
    # The bead spot layer shares its feature and color scopes with the UMAP, feature list, and bead sets.
    feature_type, feature_value_type, colormap_range, obs_color_encoding = vc.add_coordination(
        "featureType", "featureValueType", "featureValueColormapRange", "obsColorEncoding",
    )
    feature_type.set_value("gene")
    feature_value_type.set_value("expression")
    colormap_range.set_value([0.0, 0.1])
    obs_color_encoding.set_value("cellSetSelection")
    vc.link_views_by_dict([scatterplot], {
        "featureType": feature_type,
        "featureValueType": feature_value_type,
        "featureValueColormapRange": colormap_range,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)
    vc.link_views_by_dict([feature_list], {
        "featureType": feature_type,
        "obsColorEncoding": obs_color_encoding,
    }, meta=False)
    vc.link_views_by_dict([obs_sets], {"obsColorEncoding": obs_color_encoding}, meta=False)
    vc.link_views_by_dict([spatial, layer_controller], {
        "spotLayer": CL([{
            "obsType": "bead",
            "spatialSpotRadius": SPOT_RADIUS,
            "featureType": feature_type,
            "featureValueType": feature_value_type,
            "featureValueColormapRange": colormap_range,
            "obsColorEncoding": obs_color_encoding,
        }]),
    }, scope_prefix=get_initial_coordination_scope_prefix("marshall_2022", "obsSpots"))

    vc.layout(hconcat(
        vconcat(
            scatterplot,
            spatial,
        ),
        vconcat(
            obs_sets,
            layer_controller,
        ),
        vconcat(
            obs_set_sizes,
            hconcat(
                feature_list,
                description,
            ),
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
