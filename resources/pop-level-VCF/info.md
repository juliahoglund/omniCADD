# Population-level VCF directory

Put the variant calls of several individuals of your population here. The pipeline derives allele frequencies from
the genotypes (with `vcftools --freq`); no `AF` field is needed.

## Requirements

- bgzip-compressed VCF (`.vcf.gz`) with the genotypes of multiple individuals
- **One file per chromosome**, named according to the pattern in `generate_variants.population_vcf`, which must contain
  `{chr}`, for example `chr{chr}.vcf.gz` or `DomPig_Chr{chr}.vcf.gz`
- The chromosome name inside the VCF is `chrom_prefix` (alignment setting) plus the chromosome, for example `1` or `chr1`
- Same reference build as `resources/genome/`
- High-confidence calls; only SNPs are used (indels are removed)

```
resources/pop-level-VCF/chr1.vcf.gz
resources/pop-level-VCF/chr2.vcf.gz
...
```

Alternative alleles with a frequency above `generate_variants.derive.frequency_threshold` (default 0.9) are used to
derive variants (see `workflow/scripts/variant_derivation/README.md`).
