# omniCADD Setup Guide

This page covers the general setup that applies to every environment. For running on a SLURM
cluster, continue with {doc}`HPC_SETUP`. Installation of the tools themselves is in
{doc}`installation`.

## Prerequisites

- Snakemake **≥ 8.0** (the workflow enforces this). For SLURM execution use Snakemake 9 together with
  `snakemake-executor-plugin-slurm` (see {doc}`HPC_SETUP`).
- Conda or Mamba (per-rule environments are created automatically with `--use-conda`).
- Docker (local runs) or Apptainer/Singularity (clusters) for the containerised tools.

## Configuration in short

- `config/config.default.yaml` is the fully documented template. Copy it and edit your copy; pass it
  with `--configfile`. If you pass no `--configfile`, the workflow falls back to `config/config.yaml`,
  which is a small test configuration.
- `config/config_refs.default.yaml` holds reference-data paths (the `{{OMNICADD_REF_DATA}}`
  placeholder is expanded from the environment variable of the same name, if set).
- `config/resources.yaml` sets memory, threads and time per rule (template:
  `config/resources.default.yaml`).
- `config/annot_processing_config.tsv` and `config/annot_combination_config.tsv` define how
  annotations are processed and which interaction terms are built for the model.
- `config/slurm/template/` is the SLURM profile template ({doc}`HPC_SETUP`).

All options are described in {doc}`configuration`.

## Local execution

```bash
# Create the per-rule conda environments (first run takes a while)
snakemake --use-conda --conda-create-envs-only --configfile config/my_run.yaml --cores 1

# Dry run: check the job table before starting
snakemake -n --configfile config/my_run.yaml -- <target files>

# Run
snakemake --use-conda --use-singularity --cores 8 --configfile config/my_run.yaml -- <target files>
```

Targets are the output files you want, for example
`results/dataset/derived/chr1_annotated.tsv` or `results/model/All/full.mod.pickle`. With no
target, the workflow builds everything listed in `rule all` (all eight modules).

## Containers

Six tools run in containers: `augustus`, `snpeff`, `maftools`, `gerp`, `phast` and `vep`. Their
images are set in the `containers:` block of the run config (all six are listed in
`config/config.default.yaml`), and prebuilt images are pulled automatically on first use.

**If an entry is missing, the rule runs without a container** and fails because the tool is not
installed. Always keep all six entries in your run config.

To build your own images, see `workflow/docker/` and
`scripts/utilities/build_containers.sh` (images are also built by the GitHub Actions workflows in
`.github/workflows/`).

## Directory layout

```
omniCADD/
├── snakefile                 # Entry point and `rule all`
├── config/                   # Run configs, resources.yaml, annotation tsv files
│   └── slurm/template/       # SLURM profile template
├── workflow/
│   ├── rules/                # One .smk file per module (e.g. ancestral_generation.smk)
│   ├── scripts/              # Scripts, one folder per module
│   ├── envs/                 # Conda environments
│   └── docker/               # Container definitions
├── scripts/utilities/        # Helper scripts (status, benchmarks, containers, checks)
├── resources/                # Input data (genome, alignments, VCFs, tree)
├── docs/                     # This documentation
└── results/                  # Created by the workflow
```

## Troubleshooting

- **Conda environments fail to build:** make sure `conda-prefix` (profile) or `--conda-prefix` points
  to a location with enough quota and that channels are reachable from the node doing the build.
- **A tool is "not found" in a rule that should use a container:** the `containers:` entry is
  missing from your run config.
- **Unexpected reruns:** run with `-n` and read the job table. Snakemake reruns a rule when one of
  its declared input files (including scripts) is newer than its outputs.
- **Memory or time errors:** adjust the rule in `config/resources.yaml`; see {doc}`HPC_SETUP`
  for how to measure what a job really used.

More detail on the modules: {doc}`workflow`.
