# phast_annotation

**PHAST** conservation scores (phastCons and phyloP), part of **step 5**. Rules: `workflow/rules/phast_annotation.smk`.

The rules `phylo_fit`, `run_phastCons` and `run_phyloP` run the PHAST tools in the `phast` container on the alignment
chunks. The rule `wig2bed` converts the resulting wiggle files to BED with the `wig2bed` program of
[BEDOPS](https://bedops.readthedocs.io/) (installed in `workflow/envs/annotation.yml`), not with a script from this
folder.

The two scripts here, `wig2bed.py` and `wig2bed.R`, are **not called by any rule**. `wig2bed.R` is only a
placeholder stub.
