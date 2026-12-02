# Running the recipe

The recipe supports running the workflow using Python in a pixi environment or using Nextflow in either a pixi environment or in a Docker container.

## Step 1: Initialize the computational environment

This step can be skipped if you are using Nextflow with Docker.

Install [pixi](https://pixi.prefix.dev/latest/installation/).
We use pixi as an environment manager.

## Step 2: Configure the workflow

Edit `config/experiment.json` to set parameters specific to your experiment.
`config/defaults.yaml` contains parameters that are less likely to need changing between experiments.
See [Configuration](configs.md) for every parameter.

## Step 3: Run the workflow

### Run the workflow with Python

```bash
pixi run python run.py
```

To pass configuration files that have custom location or naming:

```bash
pixi run python run.py --defaults-config path/to/defaults.yaml --experiment-config path/to/experiment.json
```

`run.py` checks that `experiment.json` contains all required keys and then runs each step in order for which the matching `perform_*` flag is `true`.
It stops if any step exits with an error.

A single step can also be run directly by passing it the two config paths:

```bash
pixi run python scripts/1.process-SBS.py config/defaults.yaml config/experiment.json
```

### Run the workflow with Nextflow

The same steps can be run as a [Nextflow](https://www.nextflow.io/) pipeline (`main.nf`) instead of `run.py`.
Each step is still one of the `scripts/N.*.py` files; Nextflow orchestrates which steps run and in what order, based on the `perform_*` flags in your experiment config.

Install Nextflow (see the [Nextflow docs](https://www.nextflow.io/docs/latest/install.html)) then run:

```bash
pixi run nextflow run main.nf
```

To use custom configuration file locations:

```bash
pixi run nextflow run main.nf --defaults-config path/to/defaults.yaml --experiment-config path/to/experiment.json
```

Step 8 (`perform_marimo`) builds the QC reports under `QC/` but, unlike `run.py`, Nextflow does not launch the interactive notebook afterwards.
Open it yourself as described in [Prep Marimo](8.prep-marimo.md).
Step 8 needs [`uv`](https://docs.astral.sh/uv/) installed on the machine, which the Docker image does not include.

### Run Nextflow with Docker

Instead of installing the pixi environment locally, you can run every step inside a Docker container built from the same `pixi.toml` and `pixi.lock`.
Install [Docker](https://docs.docker.com/get-docker/) and make sure the daemon is running, then build the image once:

```bash
docker build -t pooled-profiling .
```

Then run the workflow with the `docker` profile:

```bash
nextflow run main.nf -profile docker
```

The container only contains the Python environment; your repo checkout and data directories (`file_location`, `library_location`) are bind-mounted automatically based on your config files, so editing scripts or configs never requires rebuilding the image — only changes to `pixi.toml` and `pixi.lock` do.
