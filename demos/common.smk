from pathlib import Path
import yaml
import platform

# Check if this is running on O2
IS_O2 = (platform.system() == "Linux")

# Root data directory on O2 (shared lab storage); each demo gets its own subdirectory.
O2_DATA_ROOT = Path("/n/data1/hms/dbmi/gehlenborg/lab/vitessce-python-demos")


def get_data_dirs(demo_dir):
    """Return (DATA_DIR, RAW_DIR, PROCESSED_DIR) for a demo.

    Locally, DATA_DIR is the relative path `data`, which resolves within the demo directory:
    when a demo Snakefile is used as a module of the top-level Snakefile,
    the module `prefix` is prepended to (relative) input/output paths automatically.
    On O2, DATA_DIR is absolute (so the module `prefix` is not applied),
    so it must include the demo directory name to keep each demo's files separate.
    """
    data_dir = (Path("data") if not IS_O2 else O2_DATA_ROOT / Path(demo_dir).name)
    return data_dir, data_dir / "raw", data_dir / "processed"

# Base URL for the SpatialData example datasets.
# Reference: https://spatialdata.scverse.org/en/stable/tutorials/notebooks/datasets/README.html
SPATIALDATA_SANDBOX_URL = "https://exampledata.scverse.org/spatialdata/spatialdata-sandbox"


# Helper functions
def str2bool(v):
    return v is not None and v.lower() in ("yes", "true", "t", "1")


def flatten(l):
    return [item for sublist in l for item in sublist]


def load_demo_outputs(demo_dir):
    """Return the list of output filenames from a demo's config.yml."""
    with open(Path(demo_dir) / "config.yml") as f:
        return yaml.safe_load(f)["output"]
