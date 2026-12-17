## Processing scripts for Vitessce demo datasets

Previously, we developed custom processing scripts for Vitessce demo data in the `vitessce-data` repository. 

However, now that there are consensus single-cell file formats (e.g., h5ad) and an ecosystem of data processing packages in the community, we aim to leverage those. Writing demo dataset processing code using Scanpy and AnnData in small Snakemake workflows in this repository should allow us to iterate more quickly and share more demos.

### Setup

The demos use [uv](https://docs.astral.sh/uv/) for environment management, and must have `uv` on the `PATH`.

The outer Snakemake environment is defined by the `demos` extra in the root `pyproject.toml`:

```sh
uv sync --extra demos
```

Each processing script in `./{demo_dir}/src/` declares its own dependencies using [PEP 723 inline script metadata](https://peps.python.org/pep-0723/) and is run by the Snakemake rules with `uv run --script`, so uv creates an isolated (cached) environment per script. The scripts depend on the local (repository) version of `vitessce` via `[tool.uv.sources]`.

To run a script manually:

```sh
uv run --script ./habib-2017/src/convert_to_zarr.py -i input.h5ad -o output.h5ad.zarr
```

### Run

From within the `demos` directory:

```sh
uv run snakemake --cores all --rerun-triggers mtime
```

Use `--dry-run` to list the jobs without running them.

Each demo is a Snakemake [module](https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html#modules) of the main `./Snakefile`, with rule names prefixed by the demo key (e.g., `habib_2017_convert_to_zarr`). Each demo can also be run on its own:

```sh
cd habib-2017
uv run snakemake --cores all
```

### Serve data locally

```sh
http-server --cors='*' --port 8000 .
```

### Add a new demo

To add a new demo, run

```sh
./create_demo.sh {new_demo_dirname}
```

Then,
- Add the demo directory name to `DEMO_DIRS` and add a `module` and `use rule` entry to the main demos workflow in `./Snakefile` (the script prints these)
- Specify the output filenames in the `output` list in `./{new_demo_dir}/config.yml`
- Fill in the Snakefile in `./{new_demo_dir}/Snakefile`
- Write the processing script(s) in `./{new_demo_dir}/src/`, declaring their dependencies in the PEP 723 `# /// script` block, and call them from rules via `uv run --script {params.script}`
- Write a `./{new_demo_dir}/README.md` describing the data source (with citations/links) and the dataset's data sharing policy
- Build the Vitessce configuration in `./{new_demo_dir}/src/vitessce_config.py` using the `VitessceConfig` and wrapper class (e.g., `AnnDataWrapper`, `SpatialDataWrapper`) APIs. The demo Snakefile's `vitessce_config` rule runs it to generate `vitessce.template.json` (see below). Do not write `vitessce.template.json` by hand.
- Test the demo by running the Vitessce frontend locally and navigating to `http://localhost:3000/?url=http://localhost:8000/{new_demo_dir}/vitessce.json`

See existing demo Snakefiles and scripts for examples.

Be sure to add comments (either in the demo-specific Snakefile or README.md file) about where raw file URLs were obtained.

Note that the name of `new_demo_dir` should match the intended key in `https://github.com/vitessce/vitessce/blob/main/src/demo/configs.js`, as this key can then be used in the documentation to point to the data processing scripts for each demo.


### Render all Vitessce config templates

To use the same configuration for both development (with localhost file URLs) and production/testing (with file URLs under `https://data-2.vitessce.io`), each demo's configuration is a Jinja2 template, `vitessce.template.json`, where `{{ base_url }}` is replaced at template render time.

The template is not written by hand. Each demo's `src/vitessce_config.py` builds it with the `VitessceConfig` and wrapper class APIs, passing file URLs such as `sdata_url="{{ base_url }}/my.spatialdata.zarr"` to the wrappers. Each demo Snakefile has a `vitessce_config` rule that runs this script to write `vitessce.template.json`, and the demo's `all` rule depends on it. See `./spatialdata-xenium-rep1/src/vitessce_config.py` for an example.

We can generate every template (via each demo's `vitessce_config` rule) and render it to `vitessce.local.json` and `vitessce.remote.json` using the following command:

```sh
uv run snakemake fill_templates -j 1
```

Templates are regenerated automatically when `src/vitessce_config.py` changes.

#### Generate and render an individual template

Template (from within the demo directory):

```sh
cd habib-2017
uv run snakemake -j 1 vitessce.template.json
```

Local:

```sh
uv run --script fill_template.py -d habib-2017 -t local > ./habib-2017/vitessce.local.json
```

Remote:

```sh
uv run --script fill_template.py -d habib-2017 -t remote -v 0.0.34 > ./habib-2017/vitessce.remote.json
```

### Configure the AWS CLI

Processed outputs are uploaded to the S3 bucket `vitessce-data-v2` (under `s3://vitessce-data-v2/vitessce-python-demos/{version}/{demo_dir}/`), which is publicly served via a CloudFront distribution at `https://data-2.vitessce.io`.

Install `aws` CLI and add to your PATH ([reference](https://docs.aws.amazon.com/cli/latest/userguide/install-cliv2-linux.html)).

Configure the AWS CLI by setting AWS environment variables ([reference](https://docs.aws.amazon.com/cli/latest/userguide/cli-configure-envvars.html)) or running `aws configure`  ([reference](https://docs.aws.amazon.com/cli/latest/userguide/cli-configure-files.html)).

### Run and deploy

```sh
uv run snakemake --cores all --rerun-triggers mtime --config upload=true
```

The default target only uploads once every demo in `DEMO_DIRS` has been processed. To upload just the demos that finished (e.g., when some source URLs are temporarily down), build with `--keep-going` and then run the `upload_finished` rule. It skips any demo whose processed outputs are not all on disk, and it never triggers processing:

```sh
uv run snakemake --cores all --rerun-triggers mtime --keep-going
uv run snakemake --cores 1 upload_finished --config upload-dry-run=true  # list what would be uploaded or skipped
uv run snakemake --cores 1 upload_finished
```

### Run on a SLURM cluster

Snakemake 8+ replaced the `--slurm` flag with an executor plugin. Install it into the environment alongside the `demos` extra:

```sh
# source ~/.bashrc_mark
# ssh-add ~/.ssh/my_id

# cd research/vitessce-python
# uv sync --extra demos
# source .venv/bin/activate
# unset CONDA_PREFIX
uv pip install snakemake-executor-plugin-slurm
# cd demos
```

Then, from within the `demos` directory:

```sh
export SLURM_ACCOUNT=$(sshare -u me -U | cut -d ' ' -f 1 | tail -n 1)
# Temporary files go in personal scratch space (/n/scratch/users/<first letter of username>/<username>/).
export DEMOS_TMPDIR=/n/scratch/users/${USER:0:1}/$USER/vitessce-python-demos/tmp
mkdir -p $DEMOS_TMPDIR

uv run snakemake --executor slurm -j 10 \
  --rerun-triggers mtime \
  --keep-incomplete --keep-going --latency-wait 30 \
  --default-resources slurm_account=$SLURM_ACCOUNT slurm_partition=short runtime=30 mem_mb=8000 tmpdir=$DEMOS_TMPDIR
```

Notes:
- `runtime` is in minutes (strings such as `runtime="2h"` also work). If `slurm_account` is omitted, the plugin tries to guess it, but setting it explicitly is safer.
- Without `mem_mb`, jobs get Snakemake's default (about 1 GB or twice the input size), which is too little for most SpatialData and AnnData demos. Adjust the global default as needed, or set `resources: mem_mb=..., runtime=...` on individual heavy rules.
- A rule's `threads:` maps to `--cpus-per-task`.
- Snakemake sets each job's `TMPDIR` from the `tmpdir` resource (default: the system temp directory, i.e., node-local `/tmp`). The directory must exist: if it does not, Python's `tempfile` silently falls back to `/tmp`. The demo scripts that morton-sort points point dask's spill/shuffle files at `tempfile.gettempdir()` (i.e., `TMPDIR`), overriding any `temporary-directory` in a user-level dask config.
- `uv` must be on the `PATH` on the compute nodes, and `UV_CACHE_DIR` should be on a shared filesystem so that each job does not reinstall its script's dependencies.
- The Snakemake controller process must stay alive for the whole run. Start it in `tmux` or `screen` on the login node, or submit it as its own long-running, low-resource `sbatch` job.
- Use `--dry-run` first to check that the jobs resolve.

Optionally, move these flags into a [profile](https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles), e.g., `~/.config/snakemake/slurm/config.yaml`:

```yaml
executor: slurm
jobs: 10
latency-wait: 30
keep-going: true
keep-incomplete: true
rerun-triggers: mtime
default-resources:
  slurm_partition: short
  runtime: 30
  mem_mb: 8000
```

and run:

```sh
uv run snakemake --profile slurm --default-resources slurm_account=$SLURM_ACCOUNT slurm_partition=short runtime=30 mem_mb=8000 tmpdir=$DEMOS_TMPDIR
```
