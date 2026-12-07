# Conda Environments

This directory contains the conda environment definitions of the omniCADD pipeline. Rules select their
environment with `get_conda_env("<name>")` (see `workflow/rules/common.smk`), and Snakemake creates the
environments automatically when you run with `--use-conda`. The first run needs time and disk space to build
them; use `--conda-prefix` (or `conda-prefix` in the cluster profile) to keep them on storage with enough quota.

Tools that are installed via **containers** (GERP, PHAST, VEP, mafTools, SnpEff, Augustus) are not taken from these
environments; see [`../docker/README.md`](../docker/README.md). For rules that can run either way, the conda
environment is only used as a fallback when no container is configured.

## Environment Files

| File | Python | Key packages | Used by (rules) |
|------|--------|--------------|-----------------|
| `alignment.yml` | 3.10 | minimap2, samtools, htsbox, bcftools, biopython, lz4, pigz | `clean_ambiguous`, `sort_by_chr`, `split_alignment`, and the alignment-building rules (`index_reference`, `align_species`, `filter_alignments`, `sort_bam`, `generate_consensus`) |
| `ancestor.yml` | 3.10 | biopython, msaconverter, pyfaidx, samtools, htslib, lz4, pandas | `mark_ancestor`, `gen_ancestor_seq`, `prepare_reference_genome` |
| `annotation.yml` | 3.10 | pandas, scipy, biopython, pysam, bedops (`wig2bed`), gffread, samtools, seqtk, ensembl-vep 112, phast, gerp, sift4g | Python/Perl scripts for annotation and dataset preparation: `prune_columns`, `convert_alignment`, `format_alignment`, `gerp2coords`, `wig2bed`, `combine_constraint`, `add_constraint_to_vep`, `add_constraint_to_snpeff`, `derive_impute_means`, `column_analysis`, `prepare_data`, `intersect_genomewide`, `prepare_whole_genome`, the SnpEff preparation and processing rules, `merge_vep_snpeff`, `fit_phylo_model`, `reconstruct_ancestor` |
| `common.yml` | 3.10 | bcftools, vcftools, htslib, gsl, perl, pysam | General utilities: `freq_files`, `merge_by_chr`, `process_vep`, bgzip/tabix and decompression rules, `sort_raw_scores`, `format_cadd_scores`, `index_cadd_scores`, `summarize_cadd_scores`, `decompress_genome_fasta`, `index_fasta` and similar |
| `gene_prediction.yml` | 3.10 | augustus, gffread, bedtools, samtools | `augustus_validate`, `convert_gff_to_gtf`, `prepare_annotation_for_snpeff` |
| `model.yml` | 3.9 | scikit-learn, scipy, numpy, pandas, joblib, threadpoolctl (installed via the `pip:` section) | `fold_data`, `train_model`, `final_model`, `evaluate_models` |
| `r_stats.yml` | R 4.3 | ggplot2, dplyr, tidyr, rmarkdown, knitr | `create_summary`, `create_datafiles` (summary report) |
| `score.yml` | 3.10 | scikit-learn, pandas, numpy, scipy, biopython, natsort, bcftools, bedtools, gatk 3.6, java 8 | `generate_all_variants`, `score_variants`, `assign_phred_scores`, `process_genome_snpeff` |
| `simulation.yml` | 3.10 | pysam, numpy, natsort, tqdm | `gen_derived`, `snp_filter`, `create_parameters`, `process_parameters`, `simulate_snps`, `simulate_indels`, `filter_variants`, `check_substitutions_rates`, `trim_vcf` |

The exact package lists, including pinned versions, are in the `.yml` files; they are the authority. The table
above is a summary.

## Notes

- **VEP version**: `annotation.yml` installs VEP 112, but the VEP container used by default is release 111 and the
  cache must match the VEP version that runs. If you rely on the conda fallback, use a matching cache.
- **Channels**: environments use `conda-forge` and `bioconda` (some also `defaults`, `pytorch` or `r`). Use strict
  channel priority:

  ```yaml
  channels:
    - conda-forge
    - bioconda
    - defaults
  channel_priority: strict
  ```

- **Isolation**: each environment is isolated to avoid dependency conflicts between, for example, the old
  Python 3.9 stack of the model and the newer scripts elsewhere.

## Requirements

- **Conda** or **Mamba** (mamba is faster at solving).
- **Disk space**: plan roughly 20 GB for all environments together.
- **RAM**: a few GB for solving the larger environments.

Create all environments in advance, without running anything:

```bash
snakemake --use-conda --conda-create-envs-only --cores 1 --configfile config/my_run.yaml -- <target files>
```
