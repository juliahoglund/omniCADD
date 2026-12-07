# variant_simulation

Scripts of **step 3**: they simulate variants from the mutation spectrum between the species of interest and the
reconstructed ancestor. Rules: `workflow/rules/variant_simulation.smk`. The method is the one published by
[Kircher et al. 2014](https://www.nature.com/articles/ng.2892); `process_parameters.py` and `simulate_variants.py`
are from that work.

| Script | Rule | What it does |
|--------|------|--------------|
| `create_parameters.py` | `create_parameters` | Estimates substitution statistics per chromosome from ancestor versus reference |
| `process_parameters.py` | `process_parameters` | Combines the statistics into one parameter set (`results/simulated_variants/params.pckl`) |
| `simulate_variants.py` | `simulate_snps`, `simulate_indels` | Simulates SNPs (and, in a separate rule, INDELs) with rates scaled by `simulate.overestimation_factor` |
| `filter_variants.py` | `filter_variants` | Removes variants at gaps or without an ancestral sequence |
| `trim_vcf.py` | `trim_vcf` | Reduces the simulated variants to the desired number |
| `check_substitution_rates.py` | `check_substitutions_rates` | Quality-control logs of the substitution rates (`results/visualisation/`) |

The genome FASTA (with index) and the chromosome-wide FASTA files that the pipeline splits are used as input.
Only the SNP result `results/simulated_variants/trimmed_snps/` is part of the default targets.

## Dependencies

`workflow/envs/simulation.yml` (pysam, numpy, natsort, tqdm).
