# snpeff_annotation

Scripts for the **SnpEff** functional annotation (the alternative to VEP, `annotation.variant_annotator: snpeff` or
`both`), part of **step 5** and step 8. Rules: `workflow/rules/snpeff_annotation.smk`.

| Script | Rule | What it does |
|--------|------|--------------|
| `SNPEff_process.py` | `process_snpeff_derived`, `process_snpeff_simulated`, `process_genome_snpeff` | Processes SnpEff VCF output (`ANN` field) into the common annotation table and checks that chromosome names agree between the VCF and the reference FASTA |

The SnpEff database is built from your gene annotation (a GFF/GTF file, or Augustus gene models from
`gene_prediction.smk`) by the `snpeff_*` preparation rules. SnpEff itself runs in the `snpeff` container (falling back to
the `augustus` image if no `snpeff` image is set).

## Dependencies

`workflow/envs/annotation.yml` for the processing; `score.yml` for `process_genome_snpeff`.
