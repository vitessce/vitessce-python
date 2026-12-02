# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "thyra==4.9.0",
# ]
# ///
"""Convert a Bruker timsTOF .d MALDI-MSI acquisition to SpatialData with Thyra.

Note: Thyra reads Bruker timsTOF data with Bruker's own SDK, which ships with Thyra
for Windows and Linux only. This step cannot run on macOS.
Reference: https://M4i-Imaging-Mass-Spectrometry.github.io/thyra/tutorial/#platform-requirements

Any other input Thyra supports (e.g., an .imzML file) also works here.
"""
import argparse

from thyra import convert_msi


def convert(input_path, output_path, dataset_id, resample_bins):
    # From Python, Thyra only resamples when a resampling_config is given.
    # An empty dict gives the same automatic choice as the `thyra` command.
    # Reference: https://M4i-Imaging-Mass-Spectrometry.github.io/thyra/settings/#convert-from-python
    resampling_config = {} if resample_bins is None else {"target_bins": resample_bins}
    convert_msi(
        input_path,
        output_path,
        dataset_id=dataset_id,
        resampling_config=resampling_config,
        include_optical=True,
        apply_optical_alignment=True,
        raise_on_failure=True,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', type=str, required=True, help='Input MSI acquisition (e.g., Bruker .d directory)')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output SpatialData .zarr store')
    parser.add_argument('--dataset-id', type=str, default='msi_dataset', help='Thyra dataset ID (prefix of element names)')
    parser.add_argument('--resample-bins', type=int, default=None, help='Number of m/z bins (default: automatic)')
    args = parser.parse_args()
    convert(args.input, args.output, args.dataset_id, args.resample_bins)
