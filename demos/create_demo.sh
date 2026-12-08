#!/usr/bin/env bash
set -o errexit
set -o pipefail

if (( $# != 1 )); then
  echo "Requires one argument, the demo name; Instead got $#." >&2
  exit 1
fi

DEMO_DIR=$1
DEMO_KEY=${DEMO_DIR//-/_}

mkdir "./$DEMO_DIR"
mkdir "./$DEMO_DIR/src"

cat << 'EOF2' > "./$DEMO_DIR/Snakefile"
include: "../common.smk"

# Absolute paths, so that this Snakefile works both standalone
# (from within this directory) and as a module of ../Snakefile.
DEMO_DIR = Path(workflow.current_basedir)
SRC_DIR = DEMO_DIR / "src"
OUTPUTS = load_demo_outputs(DEMO_DIR)
DATA_DIR, RAW_DIR, PROCESSED_DIR = get_data_dirs(DEMO_DIR)

rule all:
    input:
        [ (PROCESSED_DIR / f) for f in OUTPUTS ],
        "vitessce.template.json"

# Generate the Vitessce configuration template from src/vitessce_config.py,
# which builds the configuration with the VitessceConfig and wrapper class APIs.
# File URLs in the template contain the `{{ base_url }}` placeholder
# (rendered by the top-level `fill_templates` rule).
rule vitessce_config:
    input:
        (SRC_DIR / "vitessce_config.py")
    output:
        "vitessce.template.json"
    shell:
        '''
        uv run --script {input} -o {output}
        '''
EOF2

cat << EOF2 > "./$DEMO_DIR/config.yml"
output:
- $DEMO_DIR.h5ad.zarr
EOF2

cat << 'EOF2' > "./$DEMO_DIR/src/convert_to_zarr.py"
# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "vitessce[all,notebook]",
#   "anndata",
# ]
#
# [tool.uv.sources]
# # Use the local (repository) version of vitessce.
# vitessce = { path = "../../..", editable = true }
# ///
import argparse
from anndata import read_h5ad


def convert_h5ad_to_zarr(input_path, output_path):
    adata = read_h5ad(input_path)
    adata.write_zarr(output_path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, required=True, help='Input H5AD file')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output Zarr store')
    args = parser.parse_args()
    convert_h5ad_to_zarr(args.input, args.output)
EOF2

cat << 'EOF2' > "./$DEMO_DIR/src/vitessce_config.py"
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

from vitessce import VitessceConfig, AnnDataWrapper

BASE_URL = "{{ base_url }}"


def create_config():
    vc = VitessceConfig(schema_version="1.0.18", name="TODO")
    dataset = vc.add_dataset(name="TODO").add_object(AnnDataWrapper(
        adata_url=f"{BASE_URL}/TODO.h5ad.zarr",
        obs_feature_matrix_path="X",
    ))
    vc.layout(vc.add_view("featureList", dataset=dataset))
    return vc


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", type=str, required=True, help="Output vitessce.template.json")
    args = parser.parse_args()
    with open(args.output, "w") as f:
        json.dump(create_config().to_dict(), f, indent=2)
        f.write("\n")
EOF2

cat << EOF2
Add "$DEMO_DIR" to DEMO_DIRS in the main demos Snakefile, along with:

module $DEMO_KEY:
    snakefile: "$DEMO_DIR/Snakefile"
    prefix: "$DEMO_DIR"

use rule * from $DEMO_KEY as ${DEMO_KEY}_*
EOF2
