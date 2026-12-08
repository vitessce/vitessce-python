from pathlib import Path
import yaml
import platform

# Check if this is running on O2
IS_O2 = (platform.system() == "Linux")

# Directory / file constants.
# These are relative to the working directory of a demo.
# When a demo Snakefile is used as a module of the top-level Snakefile,
# the module `prefix` is prepended to input/output paths automatically.
DATA_DIR = (Path("data") if not IS_O2 else Path("/n/data1/hms/dbmi/gehlenborg/lab/vitessce-python-demos"))
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"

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
