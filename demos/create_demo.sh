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
touch "./$DEMO_DIR/vitessce.template.json"

cat << 'EOF2' > "./$DEMO_DIR/Snakefile"
include: "../common.smk"

# Absolute paths, so that this Snakefile works both standalone
# (from within this directory) and as a module of ../Snakefile.
DEMO_DIR = Path(workflow.current_basedir)
SRC_DIR = DEMO_DIR / "src"
OUTPUTS = load_demo_outputs(DEMO_DIR)

rule all:
    input:
        [ (PROCESSED_DIR / f) for f in OUTPUTS ]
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

cat << EOF2
Add "$DEMO_DIR" to DEMO_DIRS in the main demos Snakefile, along with:

module $DEMO_KEY:
    snakefile: "$DEMO_DIR/Snakefile"
    prefix: "$DEMO_DIR"

use rule * from $DEMO_KEY as ${DEMO_KEY}_*
EOF2
