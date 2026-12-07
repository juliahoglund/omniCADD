# ancestral_generation

Scripts of **step 1, ancestral sequence**: they turn a multi-species alignment (MAF, for example the Ensembl EPO
alignments) into one ancestral FASTA sequence per chromosome of the reference species.
Rules: `workflow/rules/ancestral_generation.smk`. The mafTools steps in between (`maf_df`, `maf_ro`, `maf_str`,
`maf_sorter`) run in the `maftools` container and have no script here.

| Script | Rule | What it does |
|--------|------|--------------|
| `clean_maf.py` | `clean_ambiguous` | Converts ambiguous IUPAC nucleotides to `N`, because mafTools only supports `N` |
| `mark_ancestor.py` | `mark_ancestor` | Finds the ancestor of two species in every alignment block and renames it (below) |
| `sort_by_chromosome.py` | `sort_by_chr` | Reads all alignment parts and stores each block in the output file of the chromosome of the species of interest |
| `extract_ancestor.py` | `gen_ancestor_seq` | Writes the ancestor of every chromosome as FASTA in reference coordinates. Skips ancestral sequences whose length differs from their annotation and sub-sequences that start inside the previously added one |
| `mark_outgroup.py` | none (not called by any rule) | Variant of `mark_ancestor.py` for the outgroup mode; kept for future use |

## How the ancestor is marked (`mark_ancestor.py`)

Every MAF block of an Ensembl EPO alignment carries its own tree in a `# tree:` line, with short species codes
(for example `Sscr_6_...` for pig, `Btau_3_...` for cow) and named ancestral nodes
(`Aseq_Ancestor_<taxid>_<n>`). For each block the script

1. looks up the leaves of the two species given by `--sp1-ab` and `--sp2-ab` (config: `mark_ancestor.sp1_tree_ab`
   and `sp2_tree_ab`) and finds their last common ancestor in the tree;
2. renames the `ancestral_sequences.Ancestor_<taxid>_<n>` row of that node to the ancestor name (`--ancestor`,
   config `mark_ancestor.name_ancestor`) and gives it the coordinates of the species of interest
   (`--sp1-label`), so it is flipped together with it;
3. **drops every other** `ancestral_sequences.*` row of the block.

Blocks that do not contain both species get no ancestor row. Marking is needed because the renamed ancestor is
protected from being removed by the later mafTools duplicate filter, and a stray, unmarked ancestor row would
otherwise be carried through as an extra pseudo-species. A log with one line per block is written to
`results/logs/mark_ancestor/<part>.log` (`not_available` marks blocks without the two species).

To check a finished run, use `scripts/utilities/check_stray_ancestral_sequences.sh`: it confirms that no
`ancestral_sequences.*` row is left in `results/alignment/sorted/chr*.maf.lz4`.

## Dependencies

`clean_maf.py` and `sort_by_chromosome.py` run in `workflow/envs/alignment.yml`; `mark_ancestor.py` and
`extract_ancestor.py` in `workflow/envs/ancestor.yml` (biopython, lz4, numpy).

The scripts originate from the CADD pipelines by Christian Gross (2017/2018) and were adapted by Seyan Hu, Job van
Schipstal and Julia Höglund; the author notes are in the file headers.
