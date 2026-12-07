# Resources Directory

This directory holds the external input data of the omniCADD pipeline. Download or link the data here before
running the workflow. The paths are set in your run configuration (see `docs/configuration.rst`), so the data can
live anywhere, for example on project storage that you symlink into `resources/`. The optional file
`config/config_refs.yaml` collects the same paths with an `{{OMNICADD_REF_DATA}}` placeholder.

## Directory structure

```
resources/
├── genome/                # Reference genome (FASTA)
├── alignment/             # Multi-species alignment (MAF), e.g. 44_mammals.epo/
├── pop-level-VCF/         # Population VCFs, one per chromosome
├── grantham_matrix/       # Amino-acid substitution scores (included)
├── tree_44_mammals.nwk    # Species tree in Newick format (included, see "Phylogenetic tree")
└── *.gff3 / *.gtf         # Gene annotation, if you use it
```

## Required resources

### 1. Reference genome (`genome/`)

The pipeline uses the genome in two forms:

| Config key | What it points to | Used for |
|------------|-------------------|----------|
| `mark_ancestor.reference_genome` | One FASTA file with the whole assembly, for example `resources/genome/Sus_scrofa_ref.fa` | Ancestor extraction, indexing, gene prediction |
| `generate_variants.reference_genome_wildcard` | One FASTA file per chromosome, with `{chr}` in the name, for example `resources/genome/Sus_scrofa_ref_{chr}.fa` | Variant derivation and simulation, annotation |

**Compressed files**: if the config names a `.fa` file and only the `.fa.gz` exists, the pipeline decompresses
it (rule `decompress_genome_fasta`). Per-chromosome files can also be created from the whole-genome file
(rule `split_fasta_by_chromosome`, output `<prefix>_chr<N>.fa`). The `.fai` index is created automatically.

**Example (pig, Ensembl)**: per-chromosome primary-assembly files and the full genome:

```bash
cd resources/genome
for c in {1..18} X; do
  wget https://ftp.ensembl.org/pub/current_fasta/sus_scrofa/dna/Sus_scrofa.Sscrofa11.1.dna.primary_assembly.${c}.fa.gz
done
wget https://ftp.ensembl.org/pub/current_fasta/sus_scrofa/dna/Sus_scrofa.Sscrofa11.1.dna.toplevel.fa.gz
```

(set `reference_genome_wildcard` to `resources/genome/Sus_scrofa.Sscrofa11.1.dna.primary_assembly.{chr}.fa`).
Other sources: [Ensembl](https://ftp.ensembl.org/pub/current_fasta/), [NCBI RefSeq](https://ftp.ncbi.nlm.nih.gov/genomes/refseq/),
[UCSC](https://hgdownload.soe.ucsc.edu/downloads.html).

**Notes**:
- Chromosome names must match the alignment and the VCF files (see `chrom_prefix` in the alignment settings).
- Use the primary assembly; avoid patches and haplotypes. The pig assembly (Sscrofa11.1) is about 0.75 GB as
  `Sus_scrofa_ref.fa.gz`.

See also [genome/info.md](genome/info.md).

---

### 2. Multi-species alignment (`alignment/`)

**Format**: MAF, gzipped, as delivered by the **Ensembl EPO pipeline**. The Ensembl files are named
`<n>_mammals.epo.<region>_<k>.maf.gz` (for the 44-species mammal alignment, over a thousand files) and go
into one folder, for example `resources/alignment/44_mammals.epo/`. Configure the folder and file type with
`ancestral_sequence.alignment.alignments.<name>.path` and `.type`.

**Why EPO**: each alignment block contains its own tree (`# tree:` line) and the reconstructed ancestral
sequences (`ancestral_sequences.*` rows). The ancestor of two chosen species is found with these
(`mark_ancestor`). Alignments without trees and ancestral sequences (for example UCSC Multiz) cannot be used
this way.

```bash
cd resources/alignment
wget -r -nd --no-parent -e robots=off -A '44_mammals.epo.*.maf.gz' \
  https://ftp.ensembl.org/pub/current_maf/ensembl-compara/multiple_alignments/44_mammals.epo/
```

**Notes**:
- The alignment must contain your reference species and the second species used for the ancestor
  (`mark_ancestor.sp1_tree_ab` and `sp2_tree_ab`).
- Species names in the files are lowercase `genus_species` labels. List the ones you want to keep in
  `species_order`; **species missing from that list are removed**.
- For species that are not part of an EPO alignment, an alignment can be built with minimap2 (under
  development, see `docs/BUILD_ALIGNMENT_WORKFLOW.md`).

See also [alignment/info.md](alignment/info.md).

---

### 3. Population VCF (`pop-level-VCF/`)

**Format**: bgzip-compressed VCF with the **genotypes of several individuals** of the population, one file per
chromosome. Allele frequencies are computed from the genotypes by the pipeline (`vcftools --freq`), so no `AF` field
is needed.

**Naming**: set `generate_variants.population_vcf` to a pattern with `{chr}`, for example
`resources/pop-level-VCF/chr{chr}.vcf.gz`. The chromosome name in the VCF is read as `chrom_prefix` + `<N>`.

**Notes**:
- Same reference build as `genome/`; chromosome names must match.
- Only SNPs are used (indels are removed) and only alternative alleles above `derive.frequency_threshold`
  (default 0.9).
- If no population VCF is available, variant derivation cannot run yet (alternatives are future work).

See also [pop-level-VCF/info.md](pop-level-VCF/info.md).

---

### 4. Phylogenetic tree

**Format**: Newick, with branch lengths. Used by GERP (`annotation.conservation.gerp.tree`), phast
(`annotation.conservation.phast.tree`) and the summary report (`stats_report.tree`).

**Branch lengths** matter for GERP: it takes them as the neutral rate, in substitutions per site (the Ensembl 44-mammal tree
has a total length of about 1.0). A tree from another source, such as a time-calibrated tree in million years, must be rescaled
first; see `docs/input_data.rst` ("Which tree GERP needs"). phast estimates its own branch lengths, so only the topology
matters there.

**Leaf labels must equal the species labels of the alignment** (lowercase `genus_species`). The Ensembl tree uses
assembly-style labels (`Sus_scrofa_reference_breed`), so convert it first:

```bash
cd resources
wget https://ftp.ensembl.org/pub/current_compara/species_trees/44_eutherian_mammals_EPO_default.nh -O tree_44_mammals.ensembl.nwk
python3 ../workflow/scripts/utilities/rename_tree_species.py tree_44_mammals.ensembl.nwk tree_44_mammals.nwk
```

The configs expect the converted tree at `resources/tree_44_mammals.nwk`. The copy of that file in the repository is the
**original Ensembl tree with its Ensembl labels**; if it still contains labels like `Sus_scrofa_reference_breed`, convert it
as above before running GERP and phast. The mapping in `rename_tree_species.py` is hardcoded for the 44-mammal tree; for other
trees, adapt it or rename the leaves yourself. If tree and alignment labels do not overlap, the conservation tools find no
species in common.

---

## Optional resources

### 5. Gene annotation

**Format**: GFF3 or GTF, for example `Sus_scrofa.Sscrofa11.1.111.chr.gff3.gz` from
[Ensembl](https://ftp.ensembl.org/pub/current_gff3/sus_scrofa/). Set `gene_annotation.source` to `gff` or `gtf`.

| You use | Gene annotation needed? |
|---------|-------------------------|
| VEP and no CDS coverage in the report | No (VEP uses its cache) |
| SnpEff | Yes: the SnpEff database is built from it (or from Augustus predictions) |
| Summary report with gene coverage (`stats_report.annotation: "True"`) | Yes (`stats_report.gff`) |

If you have none, Augustus can predict genes (`gene_annotation.source: augustus`, slow).

### 6. Grantham matrix (`grantham_matrix/`)

Amino-acid substitution severity, used when VEP results are processed (`annotation.grantham_matrix`). Both files are
included; the pipeline reads **`grantham_table.tsv`** (pairs such as `A-R 110`). `grantham_matrix.tsv` holds the same
scores in a triangular layout and is not read by the pipeline.

---

## Data size

Sizes depend on the genome, the alignment and the population. Plan for several hundred GB in total; the EPO alignment
and the population VCFs are the largest inputs, and the results of a run are larger still (see
`docs/output_data.rst`).

## Alignment-free mode

For species without an EPO alignment, the workflow can build an alignment with minimap2
(`workflow/rules/alignment_generation.smk`, `ancestral_sequence.build_alignment`). This mode is still under
development; see `docs/BUILD_ALIGNMENT_WORKFLOW.md`.

## Data citation

When using external data, cite appropriately:

- **Ensembl**: Cunningham et al. (2022) Nucleic Acids Research
- **Ensembl Compara**: Herrero et al. (2016) Database
- **UCSC Genome Browser**: Kent et al. (2002) Genome Research
