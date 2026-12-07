# combine_annotations

Scripts of **steps 5 and 6**: they prepare the alignment for conservation scoring, combine the per-chunk
conservation results, join them with the functional annotation and build the model input.
Rules: `workflow/rules/combine_annotations.smk`, `prepare_annotation.smk` and `data_preparation.smk`.

| Script | Rule | What it does |
|--------|------|--------------|
| `split_alignments.py` | `split_alignment` (checkpoint) | Splits the sorted chromosome alignment (`.maf.lz4`) into `n_chunks` chunks of blocks that contain the reference species |
| `maf2fasta.pl` | `convert_alignment` | Converts a MAF chunk to FASTA (fork of the mugsy script) |
| `format_alignments.py` | `format_alignment` | Joins the blocks of a chunk into one continuous sequence per species (species missing from a block are gap-filled) and writes an index of the reference positions |
| `prune_cols.py` | `prune_columns` | Removes all alignment columns in which the first (reference) record has a gap, so columns map one-to-one to reference positions |
| `combine_constraint.py` | `combine_constraint` | Combines per-chunk GERP, phastCons and phyloP scores into `results/annotation/constraint/constraint_chr<N>.bed` |
| `merge_annotations.py` | `add_constraint_to_vep`, `add_constraint_to_snpeff` (also `intersect_genomewide`, `merge_vep_snpeff` in step 8) | Left-joins the functional annotation with the constraint table by position into `results/dataset/{type}/chr<N>_annotated.tsv` |
| `derive_means.py` | `derive_impute_means` | Computes the mean of every column that is imputed by its mean, over all simulated variants (`imputation_dict.txt`) |
| `prepare_annotated_data.py` | `prepare_data` (also `prepare_whole_genome` in step 8) | Imputes, adds missing-value indicators, one-hot encodes categorical columns, adds interaction terms and writes the sparse `.npz` matrix, `.meta.csv.gz` (label and metadata) and `.columns.csv` |
| `column_analysis.py` | `column_analysis` | Quality-control tables on the relevance and correlation of the annotation columns |

`merge_annotations.py`, `derive_means.py` and `prune_cols.py` stream their input (in chunks or record by record) so
that memory stays small for the largest chromosomes.

The behaviour of `prepare_annotated_data.py` and `derive_means.py` is controlled by
`config/annot_processing_config.tsv` (types, imputation, missing indicators) and
`config/annot_combination_config.tsv` (interaction terms); see `docs/configuration.rst`.

## Dependencies

Python 3 with pandas, scipy and biopython, provided by `workflow/envs/annotation.yml`
(`split_alignments.py` runs in `alignment.yml` for lz4 support). Snakemake creates the environments with `--use-conda`.

## Adapted from other software

* `maf2fasta.pl`: [mugsy](https://github.com/kloetzl/mugsy/blob/master/maf2fasta.pl)
* `split_alignments.py`: [the virtual laboratory](https://thevirtuallaboratory.com/blog/splitting-a-multi-fasta)
* `prune_cols.py`: [compbio-utils](https://github.com/andreas-wilm/compbio-utils/blob/master/prune_aln_cols.py)
