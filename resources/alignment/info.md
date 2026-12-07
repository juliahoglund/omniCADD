# Multi-species alignment directory

Put the alignment of your species with related species here, as **Ensembl EPO** MAF files. See
[../README.md](../README.md#2-multi-species-alignment-alignment) for why EPO is required (the blocks carry the trees and
ancestral sequences that the ancestor is derived from).

## Format

- MAF, gzipped (`.maf.gz`), one file per alignment region as delivered by Ensembl, in one folder, for example
  `resources/alignment/44_mammals.epo/` (file names look like `44_mammals.epo.1_1.maf.gz`)
- The alignment must contain your reference species and the two species used to define the ancestor
- Configure folder and type with `ancestral_sequence.alignment.alignments.<name>.path` / `.type`, and list the species to keep
  in `species_order` (species that are not listed are removed)

## Download (Ensembl EPO)

```bash
cd resources/alignment
# 44 eutherian mammals
wget -r -nd --no-parent -e robots=off -A '44_mammals.epo.*.maf.gz' \
  https://ftp.ensembl.org/pub/current_maf/ensembl-compara/multiple_alignments/44_mammals.epo/
```

Other EPO alignments are published in the same directory of the Ensembl FTP site (for example `22_primates.epo`,
`12_fish.epo`, `34_amniotes.epo`). When you use another alignment, set the species labels, `species_order`, the species
codes `sp1_tree_ab` and `sp2_tree_ab` and the matching tree accordingly.

## Alignments that are not EPO

Alignments without per-block trees and ancestral sequences (for example UCSC Multiz) cannot be used for the ancestor
step. For species that are not in an EPO alignment, see the alignment-free workflow
(`docs/BUILD_ALIGNMENT_WORKFLOW.md`, under development).

Keep the files compressed; the pipeline reads `.maf.gz` directly.
