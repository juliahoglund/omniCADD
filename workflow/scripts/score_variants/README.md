# score_variants

Scripts of **step 8**: they score every possible substitution of the genome with the trained model and convert the
scores to PHRED scale. Rules: `workflow/rules/score_variants.smk`.

| Script | Rule | What it does |
|--------|------|--------------|
| `create_variants.py` | `generate_all_variants` (checkpoint) | Iterates over the reference sequence and writes all possible substitutions, in blocks of `parallelization.whole_genome_positions_per_file` positions |
| `model_predict.py` | `score_variants` | Loads prepared blocks, scales them with the saved `StandardScaler` and writes the model's predicted probability of the simulated class as the **RAW** score |
| `assign_phred_scores.py` | `assign_phred_scores` | Takes the RAW scores sorted in descending order and assigns `PHRED = -10 * log10(rank / total)` (rank 1 = highest score) |

The other rules of this step reuse the annotation scripts of the earlier steps: VEP (`vep_annotation/`), SnpEff
(`snpeff_annotation/`), the constraint join and `prepare_annotated_data.py` (`combine_annotations/`).

This is the most demanding step in disk space and run time. Per-block annotation files are deleted automatically, the
RAW and PHRED tables are large, and the intermediates can be removed once `results/cadd_scores/` is complete (see
`docs/output_data.rst`). The final files are `#Chrom Pos Ref Alt RAW PHRED`, sorted by position, bgzip-compressed and
tabix-indexed.

## Dependencies

`workflow/envs/score.yml` (scikit-learn, pandas, numpy, biopython); VEP runs in its container.
