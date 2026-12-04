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

To use the same configuration for both development (with localhost file URLs) and production/testing (with AWS/GCP file URLs), each demo's configuration is a Jinja2 template, `vitessce.template.json`, where `{{ base_url }}` and `{{ base_url_gcp }}` are replaced at template render time.

The template is not written by hand. Each demo's `src/vitessce_config.py` builds it with the `VitessceConfig` and wrapper class APIs, passing file URLs such as `sdata_url="{{ base_url }}/my.spatialdata.zarr"` to the wrappers (use `{{ base_url_gcp }}` for `.ome.zarr` outputs, which are uploaded to GCS). Each demo Snakefile has a `vitessce_config` rule that runs this script to write `vitessce.template.json`, and the demo's `all` rule depends on it. See `./spatialdata-xenium-rep1/src/vitessce_config.py` for an example.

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
uv run --script fill_template.py -d habib-2017 -t remote -v 0.0.33 > ./habib-2017/vitessce.remote.json
```

### Configure AWS and Google Cloud CLIs

Install `aws` CLI and add to your PATH ([reference](https://docs.aws.amazon.com/cli/latest/userguide/install-cliv2-linux.html)).

Install `gcloud` and `gsutil` and add to your PATH ([reference](https://cloud.google.com/storage/docs/gsutil_install#linux)).

Configure the AWS CLI by setting AWS environment variables ([reference](https://docs.aws.amazon.com/cli/latest/userguide/cli-configure-envvars.html)) or running `aws configure`  ([reference](https://docs.aws.amazon.com/cli/latest/userguide/cli-configure-files.html)).

Configure the Google Cloud CLI by running `gcloud auth login` ([reference](https://cloud.google.com/sdk/gcloud/reference/auth/login)).

### Run and deploy

```sh
uv run snakemake --cores all --rerun-triggers mtime --config upload=true
```