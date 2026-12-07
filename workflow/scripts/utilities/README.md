# utilities

Helper scripts used by other scripts or run by hand. Repository-level shell helpers (pipeline status, benchmarks,
container builds, the stray-ancestor check) are in `scripts/utilities/` at the repository root, not here.

| Script | Used by | What it does |
|--------|---------|--------------|
| `data_helper.py` | `fold_data.py`, `train_model.py` (and its tests in `scripts/tests/`) | Library for loading and saving the sparse `.npz` files with their metadata and column files |
| `split_fasta_by_chromosome.py` | the alignment-building rule `split_by_chromosome` (Snakemake `script:`) | Writes every chromosome of a consensus multi-FASTA to `chr<N>.fa`; matches record names with or without a `chr` prefix and fails if a requested chromosome is missing. Runs in `alignment.yml` |
| `rename_tree_species.py` | by hand | Renames the leaf labels of the 44-mammal Ensembl species tree (`Genus_species_Assembly...`) to the lowercase `genus_species` labels used in the alignment, with a hardcoded mapping. Without this, GERP and phast see no overlap between the tree and the alignment. Usage: `python3 rename_tree_species.py INPUT.nwk OUTPUT.nwk` |
| `extract_true_species.py` | by hand | Lists the species labels of `resources/tree_44_mammals.nwk` |
| `format_pairwise_alignment.py` | not called by any rule | Converts a MAF file to FASTA |
| `fasta2bed.py` | not called by any rule | Imports `process_fasta` from `data_helper`, which does not exist, so it does not run. The report rule uses `summary_report/fasta2bed.py` |
| `emftomaf.pl` | not called by any rule | Ensembl EMF to MAF converter |
