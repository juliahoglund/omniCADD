# summary_report

R and Python scripts of **step 4**: an HTML report on the extracted ancestor and the simulated and derived variants.
Rules: `workflow/rules/summary_report.smk`. Output: `results/visualisation/stats_report.html`.

| Script | Rule | What it does |
|--------|------|--------------|
| `generate_summary_info.R` | `create_summary` | Reads the simulated, filtered and derived VCFs, the ancestral sequences and the QC logs and saves the data used for the plots as `graphs.RData` (also writes the chromosome "ideogram" file) |
| `fasta2bed.py` | `create_input` | Converts the genome-wide ancestor FASTA to BED and computes coverage of gene (CDS) regions (only if `stats_report.annotation` is `"True"`) |
| `stats_report.R` | `create_datafiles` | R Markdown document rendered with `rmarkdown::render`; parameters are the tree, the ideogram, optional annotation/coverage files and the ingroup and outgroup names |
| `assets/` | - | Fonts used by the report |

`stats_report_pig_example.html` and `stats_report_boar_example.html` are example reports.

The rule `summary_report_with_gene_prediction` (per-chromosome reports in `results/summary/`) is defined in `summary_report.smk` but is **not part of any target** and cannot run as written: it reads `results/annotation/combined/<type>/chr<N>_combined.tsv`, which no rule produces, and calls `generate_summary_info.R` with positional arguments, whereas the script takes options (`-s`, `-t`, `-d`, ...).

**Memory**: with many simulated variants, `generate_summary_info.R` can need a lot of RAM to create the R data file
used for the visualisation.

**Species names**: `stats_report.ingroup` and `outgroup` must be written in lowercase and without underscore, as
they appear in the tree file, for example `sus scrofa`. If no ideogram or tree can be provided, the parameter defaults
to `None` and the script does not use it.

The report shows, among others: the node used for reconstructing the ancestor, the distribution of simulated and
derived variants over the genome, how much of the reference has an aligned ancestor, the number and types of
simulated mutations, and a phylogenetic tree (if provided).

## Dependencies

`workflow/envs/r_stats.yml` (R 4.3, ggplot2, dplyr, rmarkdown, knitr).
