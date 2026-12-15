# Docker Containers

This directory contains the Dockerfiles for tools that are difficult to install through conda or need legacy
environments. Rules run them through Apptainer/Singularity (or Docker); the images are chosen in the
`containers:` block of the run configuration.

## How containers are selected

```yaml
containers:
  augustus: "docker://quay.io/biocontainers/augustus:3.5.0--pl5321h9f8466b_5"
  snpeff:   "docker://biocontainers/snpeff:v5.1.0_cv1"
  maftools: "docker://juliahoglund/maftools:latest"
  gerp:     "docker://juliahoglund/gerp:2.1"
  phast:    "docker://juliahoglund/phast:1.9.7"
  vep:      "docker://ensemblorg/ensembl-vep:release_111.0"
```

A rule reads its image with `config.get("containers", {}).get("<tool>")`. **A missing entry is not an error**: the
rule then runs without a container and fails because the tool is not installed on the host. Keep all six entries
(`config/config.default.yaml` lists them). Run Snakemake with `--use-singularity` (Apptainer/Singularity) and, on
clusters, bind every directory the containers must read or write with `--singularity-args "-B <path>:<path>"`;
otherwise outputs written inside the container may never appear on the host. See
[`docs/HPC_SETUP.md`](../../docs/HPC_SETUP.md).

## Which rules use which container

| Container key | Used by rules |
|---------------|---------------|
| `maftools` | `maf_df`, `maf_ro`, `maf_str`, `maf_sorter` (mafDuplicateFilter, mafRowOrderer, mafStrander, mafSorter) |
| `gerp` | `compute_gerp` (`gerpcol`) |
| `phast` | `phylo_fit`, `run_phastCons`, `run_phyloP` |
| `vep` | `run_vep`, `run_genome_vep`, `vep_cache` |
| `snpeff` | the SnpEff database-build and run rules (falls back to the `augustus` image if `snpeff` is not set) |
| `augustus` | `augustus_predict_genes` |

## Dockerfiles

| Folder | Image tag file (`TAG`) | Base image | Notes |
|--------|------------------------|------------|-------|
| `mafTools/` | `2026.04.06` | `python:2.7.18-stretch` | mafTools needs Python 2.7 (Debian Stretch is end-of-life, archive repositories are used). Pushed as `juliahoglund/maftools` |
| `gerp/` | `2.1` | `quay.io/biocontainers/gerp:2.1--he1b5a44_1` | GERP++ is hard to compile on modern systems, so the BioContainers build is used. Pushed as `juliahoglund/gerp` |
| `phast/` | `1.9.7` | `quay.io/biocontainers/phast:1.9.7--h7eac25e_0` | Pushed as `juliahoglund/phast` |
| `vep/` | `111.0` | `ensemblorg/ensembl-vep:release_111.0` | Pinned to release 111.0 for reproducibility; the cache must match this release |
| `snpeff/` | `5.1.0` | `condaforge/miniforge3` | Optional own build; the default config uses `biocontainers/snpeff:v5.1.0_cv1` |
| `augustus/` | `bioconda-3x` | `condaforge/miniforge3` | Optional own build; the default config uses the BioContainers image |
| `sift4g/` | - | `ubuntu:20.04` | SIFT4G is **not implemented** in the workflow yet; not built automatically |
| `renv/` | - | `r-base` | Full R environment (`renv.lock` build context); not referenced by the rules, the summary report uses `envs/r_stats.yml`; not built automatically |

The `TAG` file holds the version tag that is pushed in addition to `latest`.

## Building and publishing

Images for `mafTools`, `gerp`, `phast`, `vep`, `snpeff` and `augustus` are built and pushed to Docker Hub by the
GitHub Actions workflows `.github/workflows/build-<tool>-dockerhub.yml`. They run on every push that touches the
corresponding folder, or manually (`workflow_dispatch` with an optional tag). Each push is tagged with the `TAG`
value, `latest`, the branch and the short commit SHA. The `maftools` build is multi-architecture
(amd64 and arm64); the others are amd64. A fork needs the repository secrets `DOCKERHUB_USERNAME` and
`DOCKERHUB_TOKEN`.

To build locally, run from the repository root:

```bash
bash scripts/utilities/build_containers.sh mafTools     # one image: mafTools, sift4g, gerp, phast, renv, augustus, snpeff or vep
bash scripts/utilities/build_containers.sh all          # all of them (default)
bash scripts/utilities/build_containers.sh push         # push all to Docker Hub
```

Set `REGISTRY_PREFIX` at the top of the script to your Docker Hub user name. The script tags every image
`<user>/<folder-name>:latest`, so the mafTools image is `<user>/mafTools:latest`, whereas the CI builds and the
default config use `maftools` (lowercase). Retag the image or adjust the `containers:` entry accordingly.

## Using a container by hand

```bash
docker run --rm -v $(pwd):/data juliahoglund/gerp:2.1 gerpcol -f /data/alignment.fa -t /data/tree.nwk -e sus_scrofa
```

On HPC systems Apptainer/Singularity converts Docker images automatically; set the cache location with
`apptainer-prefix` in the profile.

## System requirements

- **Building**: Docker Desktop (macOS/Windows) or Docker Engine (Linux), several GB of disk space.
- **Running**: Apptainer/Singularity 3+ on clusters, or Docker.

## Future improvements

- Automated tests for the containers
- A container for the R summary report that the rules actually use
- SIFT4G container once SIFT scoring is implemented


## Env images (`envs/`)

One image per frozen conda env (`alignment`, `ancestor`, `annotation`, `common`, `model`, `r_stats`, `score`,
`simulation`), built by `envs/Dockerfile` from the exact package lists in `locks/` and pushed by
`.github/workflows/build-envs-dockerhub.yml` as `omnicadd-<env>`. Enable them in the run config:

```yaml
env_containers:
  score: "docker://juliahoglund/omnicadd-score:2026.12"
```

An env listed there runs its rules in the image (`get_env_container()` in `rules/common.smk`) and `get_conda_env()`
returns `None` for it; an env that is not listed keeps using its conda env. `envs/verify_env.sh` checks an image
against its lock files, and `envs/test_*.sh` compare a rule's output in the container and in the conda env.
