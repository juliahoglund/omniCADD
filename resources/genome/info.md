# Reference genome directory

Put the reference genome of your species here. The pipeline needs it as one whole-genome FASTA and as one
FASTA per chromosome; see [../README.md](../README.md#1-reference-genome-genome) for how the two are configured and how
the per-chromosome files can be derived.

## Format

- FASTA, optionally gzipped (`.fa.gz`; the pipeline decompresses files that the config refers to as `.fa`)
- Primary assembly (avoid patches, haplotypes and scaffolds if possible)
- Chromosome names must match the alignment and the population VCF files

## Download (Ensembl)

```bash
cd resources/genome
# whole genome
wget https://ftp.ensembl.org/pub/current_fasta/sus_scrofa/dna/Sus_scrofa.Sscrofa11.1.dna.toplevel.fa.gz
# one file per chromosome (example: chromosome 1)
wget https://ftp.ensembl.org/pub/current_fasta/sus_scrofa/dna/Sus_scrofa.Sscrofa11.1.dna.primary_assembly.1.fa.gz
```

Other species: find them on https://ftp.ensembl.org/pub/current_fasta/. The `.fai` index is created by the pipeline.
