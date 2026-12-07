# omniCADD Workflow

This directory contains the components of the omniCADD pipeline: Snakemake rules, scripts, conda
environments and container definitions. The full documentation is on ReadTheDocs; the source is in
[`docs/`](../docs/) (see [`workflow.rst`](../docs/workflow.rst) for the detailed step descriptions and
[`configuration.rst`](../docs/configuration.rst) for all settings).

## Structure

```
workflow/
├── rules/          # Snakemake rule files, one per module (+ shared helpers)
├── scripts/        # Python/Perl/R scripts, one folder per module
├── envs/           # Conda environment definitions
├── docker/         # Dockerfiles for tools that run in containers
└── README.md       # This file
```

The entry point is the `snakefile` in the repository root.

## Pipeline Steps

The workflow has eight steps. Each step is implemented by one or more rule files, with its scripts in the
folder of the same module name.

| Step | Purpose | Rule files (`rules/`) | Scripts (`scripts/`) |
|------|---------|-----------------------|----------------------|
| 1 | Ancestral sequence | `ancestral_generation.smk` (alternatives: `ancestral_reconstruction.smk`, `alignment_generation.smk`) | `ancestral_generation/` |
| 2 | Derive variants | `variant_derivation.smk` | `variant_derivation/` |
| 3 | Simulate variants | `variant_simulation.smk` | `variant_simulation/` |
| 4 | Summary report | `summary_report.smk` | `summary_report/` |
| 5 | Annotate variants | `vep_annotation.smk`, `snpeff_annotation.smk`, `gene_prediction.smk`, `gerp_annotation.smk`, `phast_annotation.smk`, `prepare_annotation.smk` | `vep_annotation/`, `snpeff_annotation/`, `gerp_annotation/`, `phast_annotation/` |
| 6 | Combine annotations, prepare model data | `combine_annotations.smk`, `data_preparation.smk` | `combine_annotations/` |
| 7 | Train and test the model | `train_test_model.smk` | `train_test_model/` |
| 8 | Score all variants | `score_variants.smk` | `score_variants/` |

Shared helpers: `config_helpers.smk` (data-tier presets and which rules are included) and `common.smk`
(input-file selection and `get_resource()` / `get_conda_env()`). Generic helper scripts are in `scripts/utilities/`.

### Step 1: Ancestral sequence
Reconstruct the ancestor shared by the species of interest and a comparison species from a multi-species
alignment: clean the alignment (`clean_ambiguous`), mark the ancestor row (`mark_ancestor`), deduplicate
(`maf_df`), order the species (`maf_ro`), merge per chromosome (`sort_by_chr`), orient strands (`maf_str`),
sort blocks (`maf_sorter`) and extract the sequence (`gen_ancestor_seq`).
**Output**: `results/ancestral_seq/<name_ancestor>/chr<N>.fa` and `results/alignment/sorted/chr<N>.maf.lz4`.

### Step 2: Derive variants
Find population variants that differ from the ancestor (five cases, see
[`scripts/variant_derivation/README.md`](scripts/variant_derivation/README.md)) and keep isolated SNPs.
**Output**: `results/derived_variants/singletons/chr<N>.vcf`.

### Step 3: Simulate variants
Estimate substitution rates from ancestor versus reference and simulate unselected SNPs with the same
spectrum (rates scaled by `overestimation_factor`, default 5; algorithm from Kircher et al. 2014).
**Output**: `results/simulated_variants/trimmed_snps/chr<N>.vcf`.

### Step 4: Summary report
HTML report on the ancestor and on simulated and derived variants (R).
**Output**: `results/visualisation/stats_report.html`.

### Step 5: Annotate variants
Functional annotation with VEP (container) or SnpEff, and conservation scores computed on the sorted alignment:
the alignment is split into `n_chunks` chunks per chromosome (checkpoint `split_alignment`), converted to FASTA,
pruned to reference positions, and scored with GERP (`gerpcol`) and phast (`phyloFit`, `phastCons`, `phyloP`).
**Output**: `results/annotation/{vep,snpeff}/{type}/chr<N>_*.tsv` and per-chunk conservation files.

### Step 6: Combine annotations and prepare model data
Combine the chunk scores into `results/annotation/constraint/constraint_chr<N>.bed` (`combine_constraint`), join
them to the functional annotation (`add_constraint_to_vep` / `add_constraint_to_snpeff`), derive imputation means
and convert each table to a sparse model matrix (`prepare_data`).
**Output**: `results/dataset/{derived,simulated}/chr<N>_annotated.tsv`, `chr<N>.npz` (+ `.meta.csv.gz`,
`.columns.csv`) and `results/dataset/imputation_dict.txt`.

### Step 7: Train and test the model
Logistic regression (scikit-learn, L2) separating derived (label 0) from simulated (label 1) variants:
stratified k-fold cross-validation over a grid of C values (`fold_data`, `train_model`, `evaluate_models`), then the
final model on all folds with the parameters in `model.final_params`.
**Output**: `results/model/All/full.mod.pickle`, `full.scaler.pickle`, `full.mod.weights.csv`,
`model_evaluation_summary.tsv`, `best_parameters.json`.

### Step 8: Score variants
Generate every possible SNP in blocks (checkpoint `generate_all_variants`), annotate it, score it with the final
model (RAW = predicted probability of the simulated class) and convert ranks to PHRED:
`PHRED = -10 * log10(rank / total)` (rank 1 = highest RAW score).
**Output**: `results/cadd_scores/chr<N>.tsv.gz` (tabix-indexed) and `scoring_summary.txt`.

## Data Flow

```
External resources → Step 1: Ancestral sequence
                          ↓
       ┌──────────────────┴──────────────────┐
       ↓                                     ↓
Step 2: Derive variants             Step 3: Simulate variants
   (label 0)                            (label 1)
       ↓                                     ↓
       └──────────────────┬──────────────────┘
                          ↓
                Step 5: Annotate (VEP/SnpEff + GERP, phast)
                          ↓
                Step 6: Combine, prepare model data
                          ↓
                Step 7: Train and test the model
                          ↓
                Step 8: Score all variants → CADD scores

Step 4 (Summary report) needs steps 1-3 and is independent of the rest.
```

## Conda Environments

One environment per kind of work, created automatically with `--use-conda`. See
[envs/README.md](envs/README.md) for contents and which rules use which.

| Environment | Used for |
|-------------|----------|
| `alignment.yml` | Alignment building and processing (minimap2, samtools, lz4) |
| `ancestor.yml` | Marking and extracting the ancestor |
| `annotation.yml` | Annotation glue, constraint tables, dataset preparation (Python/Perl) |
| `common.yml` | General utilities (bcftools, vcftools, htslib) |
| `gene_prediction.yml` | Augustus and gene-annotation helpers |
| `model.yml` | Model training (scikit-learn) |
| `score.yml` | Genome-wide variant generation and scoring |
| `simulation.yml` | Variant derivation and simulation |
| `r_stats.yml` | Summary report (R) |

## Containers

Six tools run in containers, set through the `containers:` block of the run configuration (see
[docker/README.md](docker/README.md)): `maftools`, `gerp`, `phast`, `vep`, `snpeff`, `augustus`. A missing entry
means the rule runs without a container and fails because the tool is not installed.

## Current Limitations

- **Alignment-free mode**: the rules for species without an alignment (`alignment_generation.smk`,
  `ancestral_reconstruction.smk`) are still under development.
- **VEP cache**: automatic installation may fail; use an existing cache and bind it into the container.
- **Memory**: the largest chromosomes need a lot of memory (for the pig, sorting the chr1 alignment needs about
  78 GB). The model stage loads all training chromosomes at once. See `config/resources.yaml`.
- **SIFT**: not implemented yet.

## Future Development

- Complete alignment-free rule integration
- Variant derivation without a population VCF
- Reduce the memory use of the model stage

Per-folder details: `scripts/<module>/README.md`.
