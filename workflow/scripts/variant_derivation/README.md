# variant_derivation

Scripts of **step 2**: they derive variants of the reference species from population data and the extracted
ancestral sequence. Rules: `workflow/rules/variant_derivation.smk`.

| Script | Rule | What it does |
|--------|------|--------------|
| `derive_variants.py` | `gen_derived` | Goes through the ancestral sequence and compares ancestor, reference and population allele frequencies (five cases below) |
| `filter_snps.py` | `snp_filter` | Splits the derived variants into isolated SNPs (`singletons`, used for training) and series of adjacent SNPs |

Allele frequencies are computed first by the rule `freq_files` from the individual-level VCF files you provide
(multiple samples of a population); only alternative alleles above `generate_variants.derive.frequency_threshold`
(default 0.9) are used.

The identification is based on five cases:

| Cases | 1 | 2 | 3 | 4 | 5 |
|:--|:--|:--|:--|:--|:--|
| *Ancestor* | C | C | C | C | C |
| *Reference* | C | A>0.9 | A | A>0.9 | A |
| *Alternative* | A>0.9 | G | G>0.9 | C | A |

- **Case 1**: reference and ancestor are the same at the position, but the population has a nearly fixed derived variant (>0.9).
- **Case 2**: reference and ancestor differ and the reference allele has a frequency >0.9.
- **Case 3**: reference and ancestor differ, but a third allele in the population has a frequency >0.9.
- **Case 4**: reference and ancestor differ, but the alternative allele in the population is not the one in the reference, i.e. it is most likely ancestral; the population reference allele at >0.9 is what is wanted.
- **Case 5**: the ancestral and the reference allele differ at the position.

*Case X: reference and ancestor differ but the population file has no data at the position. If it is a true variant and
true missingness, it could be assumed to be fixed in the reference population and therefore monomorphic in the
reference.* **Not implemented yet.**

## Dependencies

`workflow/envs/simulation.yml` (pysam, numpy, natsort); `freq_files` runs in `common.yml` (vcftools).

## To do

- Alternative ways of deriving variants when no population-level data is available.
