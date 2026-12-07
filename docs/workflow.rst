Workflow Overview
=================

omniCADD computes CADD scores in eight steps. This page describes what each step does, which Snakemake
rules implement it, and which files it produces. Settings are described in :doc:`configuration`, the
resulting files in :doc:`output_data`.

Interactive Workflow Diagram
-----------------------------

.. raw:: html

   <div style="border: 1px solid #ccc; border-radius: 8px; overflow: hidden; margin: 20px 0;">
      <iframe src="_static/omniCADD_workflow_dag.html"
              width="100%"
              height="900px"
              style="border: none; display: block;">
      </iframe>
   </div>
   <p style="text-align: center; margin-top: -10px;">
      <a href="_static/omniCADD_workflow_dag.html" target="_blank"
         style="font-size: 0.9em; color: #2980B9;">
         ↗ Open interactive diagram in new window
      </a>
   </p>

The diagram shows the pipeline with color-coded swimlanes for the data tiers (standard and limited), nodes
with configuration details, and highlight toggles for the conservation paths.

Pipeline Architecture
---------------------

.. code-block:: text

   External resources (genome, alignment, population VCF, tree)
                    ↓
         Step 1: Ancestral sequence
                    ↓
      ┌─────────────┴─────────────┐
      ↓                           ↓
   Step 2: Derive           Step 3: Simulate
   variants (label 0)       variants (label 1)
      ↓                           ↓
      └─────────────┬─────────────┘
                    ↓
         Step 5: Annotate variants
         (VEP or SnpEff + GERP, phastCons, phyloP)
                    ↓
         Step 6: Combine annotations, prepare model data
                    ↓
         Step 7: Train and test the model
                    ↓
         Step 8: Score every possible SNP
                    ↓
              CADD scores

   Step 4: Summary report (needs steps 1-3, independent of the rest)

The model learns to separate **derived** variants (real variants that survived in the population, label 0,
"benign") from **simulated** variants (random mutations that natural selection has not filtered, label 1,
"deleterious-enriched"), as in the original CADD method (Kircher et al. 2014).

Where each step lives
---------------------

.. list-table::
   :header-rows: 1
   :widths: 6 28 30 36

   * - Step
     - Rule file (``workflow/rules/``)
     - Scripts (``workflow/scripts/``)
     - Main output
   * - 1
     - ``ancestral_generation.smk`` (also ``ancestral_reconstruction.smk``, ``alignment_generation.smk``)
     - ``ancestral_generation/``
     - ``results/ancestral_seq/<name>/chr<N>.fa``
   * - 2
     - ``variant_derivation.smk``
     - ``variant_derivation/``
     - ``results/derived_variants/singletons/chr<N>.vcf``
   * - 3
     - ``variant_simulation.smk``
     - ``variant_simulation/``
     - ``results/simulated_variants/trimmed_snps/chr<N>.vcf``
   * - 4
     - ``summary_report.smk``
     - ``summary_report/``
     - ``results/visualisation/stats_report.html``
   * - 5
     - ``vep_annotation.smk``, ``snpeff_annotation.smk``, ``gene_prediction.smk``, ``gerp_annotation.smk``,
       ``phast_annotation.smk``, ``prepare_annotation.smk``
     - ``vep_annotation/``, ``snpeff_annotation/``, ``gerp_annotation/``, ``phast_annotation/``
     - ``results/annotation/{vep,snpeff}/{type}/chr<N>_*.tsv``, per-chunk GERP/phast scores
   * - 6
     - ``combine_annotations.smk``, ``data_preparation.smk``
     - ``combine_annotations/``
     - ``results/dataset/{type}/chr<N>_annotated.tsv`` and ``.npz``
   * - 7
     - ``train_test_model.smk``
     - ``train_test_model/``
     - ``results/model/All/``
   * - 8
     - ``score_variants.smk``
     - ``score_variants/``
     - ``results/cadd_scores/chr<N>.tsv.gz``

``{type}`` is ``derived`` or ``simulated``; ``<N>`` is a chromosome from ``chromosomes.karyotype``.

Workflow Steps
--------------

Step 1: Ancestral sequence
~~~~~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: Obtain, for each chromosome of the reference species, the sequence of the ancestor shared with
a chosen comparison species (for the pig, the pig-cow ancestor). Differences between this ancestor and the
reference tell which alleles are derived.

**Input**: a multi-species alignment in MAF format (for example the Ensembl EPO alignments, delivered as
many files), the reference genome and the species settings in ``mark_ancestor`` and
``ancestral_sequence.alignment`` (:doc:`configuration`).

**Rules** (``ancestral_generation.smk``), run in this order:

1. ``clean_ambiguous``: remove ambiguous nucleotides from each alignment file (``clean_maf: true``).
2. ``mark_ancestor``: in every alignment block, find the common ancestor of the two species given by
   ``sp1_tree_ab`` and ``sp2_tree_ab``, rename that ancestor row to ``name_ancestor`` and **drop every other**
   ``ancestral_sequences.*`` row of the block. Blocks lacking one of the two species get no ancestor row.
3. ``maf_df``: remove duplicated rows of the same species (``mafDuplicateFilter``).
4. ``maf_ro``: order the rows, reference species first, then the ancestor, then the others according to
   ``species_order`` (``mafRowOrderer``). **Species missing from the list are removed.**
5. ``sort_by_chr``: merge all parts into one MAF per chromosome.
6. ``maf_str``: put the blocks on the same strand as the reference (``mafStrander``).
7. ``maf_sorter``: sort the blocks by reference position (``mafSorter``). The result,
   ``results/alignment/sorted/chr<N>.maf.lz4``, is compressed with lz4 and is also the input of the
   conservation analysis (step 5).
8. ``gen_ancestor_seq``: write the ancestor as a FASTA sequence in reference coordinates.

Rules 1-4 run once **per alignment file** (over a thousand files for the 44-mammal EPO alignment) and are
bundled into SLURM group jobs; rules 5-8 run once per chromosome.

**Output**: ``results/ancestral_seq/<name_ancestor>/chr<N>.fa``.

**Check**: ``scripts/utilities/check_stray_ancestral_sequences.sh`` confirms that no unmarked
``ancestral_sequences`` row remains in the sorted alignments.

**Other ways to get an ancestor**: ``ancestral_sequence.source: reconstruct`` aligns an ancestral FASTA to
the reference (``ancestral_reconstruction.smk``); ``outgroup`` uses a related species; for species without
an alignment, ``alignment_generation.smk`` builds one with minimap2 (:doc:`BUILD_ALIGNMENT_WORKFLOW`).

---

Step 2: Derive variants
~~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: Find real variants of the reference species that differ from the ancestor ("derived" variants).
These become the label-0 training class.

**Input**: population VCF files (individual-level genotypes), the reference genome and the ancestral sequences.

**Rules** (``variant_derivation.smk``):

* ``freq_files``: compute population allele frequencies per chromosome.
* ``gen_derived``: compare ancestor, reference and population alleles at every position (five cases, below)
  and write the derived variants.
* ``snp_filter``: split the variants into isolated SNPs and series of adjacent SNPs. Only the isolated SNPs
  (singletons) are used.
* ``merge_by_chr``: merge the per-chromosome files of the autosomes into one VCF.

The cases, with the threshold ``derive.frequency_threshold`` (default 0.9) written as ``>0.9``:

.. list-table::
   :header-rows: 1
   :widths: 16 16 16 16 16 16

   * -
     - Case 1
     - Case 2
     - Case 3
     - Case 4
     - Case 5
   * - Ancestor
     - C
     - C
     - C
     - C
     - C
   * - Reference
     - C
     - A (>0.9)
     - A
     - A (>0.9)
     - A
   * - Alternative
     - A (>0.9)
     - G
     - G (>0.9)
     - C
     - A

* **Case 1**: reference and ancestor agree, but the population carries a nearly fixed derived allele.
* **Case 2**: reference and ancestor differ, and the reference allele is nearly fixed in the population.
* **Case 3**: reference and ancestor differ, and a third allele is nearly fixed in the population.
* **Case 4**: reference and ancestor differ, but the population allele is the ancestral one.
* **Case 5**: reference and ancestor differ.

**Output**: ``results/derived_variants/singletons/chr<N>.vcf`` (and ``series/``).

---

Step 3: Simulate variants
~~~~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: Generate random mutations with the same mutation spectrum as the real differences between the
ancestor and the reference, but without the filtering by natural selection. These are the label-1 training
class.

**Input**: reference genome and ancestral sequences.

**Rules** (``variant_simulation.smk``):

* ``create_parameters`` / ``process_parameters``: estimate the substitution rates from the differences between
  ancestor and reference and combine them into ``results/simulated_variants/params.pckl``.
* ``simulate_snps``: draw SNPs from this model. The rates are scaled by ``simulate.overestimation_factor``
  (default 5), so that enough variants can be drawn.
* ``filter_variants``: remove variants at gaps or without an ancestral sequence.
* ``trim_vcf`` / ``split_by_chrom``: trim the result and split it per chromosome.
* ``check_substitutions_rates``: quality-control logs. A separate rule, ``simulate_indels``, exists for INDELs
  but is not part of the default targets.

**Output**: ``results/simulated_variants/trimmed_snps/chr<N>.vcf``.

---

Step 4: Summary report
~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: HTML report describing the extracted ancestor and the simulated and derived variants.

**Rules** (``summary_report.smk``): ``create_summary`` prepares the data, ``create_datafiles`` renders the
report from ``workflow/scripts/summary_report/stats_report.R``. ``create_input`` adds gene (CDS) coverage if
``stats_report.annotation`` is ``"True"``.

**Output**: ``results/visualisation/stats_report.html``. The report shows, among others, the node used for
the ancestor, the distribution of simulated and derived variants over the genome, how much of the genome has
an aligned ancestor, the number of variants with an ancestor, and the types of mutations. It needs R packages
(``r_stats.yml``) and can need a lot of memory for large numbers of variants.

---

Step 5: Annotate variants
~~~~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: Describe every derived and simulated variant with functional annotations and with evolutionary
conservation.

**A. Functional annotation** (choose with ``annotation.variant_annotator``):

* **VEP** (``vep_annotation.smk``): ``run_vep`` (container) annotates the variants, ``process_vep`` reformats
  the output, adds Grantham amino-acid scores and writes ``results/annotation/vep/{type}/chr<N>_vep.tsv``.
* **SnpEff** (``snpeff_annotation.smk``): builds a database from your gene annotation and writes
  ``results/annotation/snpeff/{type}/chr<N>_snpeff.tsv``. Gene models can come from a GFF/GTF file or from
  Augustus gene prediction (``gene_prediction.smk``).

**B. Conservation** (run on the sorted alignment of step 1):

.. code-block:: text

   results/alignment/sorted/chr<N>.maf.lz4
     └─ split_alignment   (checkpoint; annotation.conservation.gerp.n_chunks chunks per chromosome)
          ├─ convert_alignment (MAF → FASTA) → format_alignment
          │        ├─ prune_columns → compute_gerp (gerpcol) → gerp2coords   → GERP scores
          │        └─ phylo_fit (substitution model per chunk) ──┐
          └─ decompress_split_maf (plain MAF) ──────────────────┴─ run_phastCons, run_phyloP → wig2bed
                                                                    → phastCons and phyloP scores

``format_alignment`` joins the blocks of a chunk into one continuous sequence per species and writes an index of
genomic positions; ``prune_columns`` removes all alignment columns in which the reference species has a gap,
so that alignment columns map one-to-one to reference positions. GERP, phastCons and phyloP are computed per
chunk in parallel; the chunk results are combined in step 6.

---

Step 6: Combine annotations and prepare model data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: Build the feature matrix that the model is trained on.

**Rules**:

* ``combine_constraint`` (``combine_annotations.smk``): combine the per-chunk GERP, phastCons and phyloP scores
  into ``results/annotation/constraint/constraint_chr<N>.bed``, one row per position
  (columns ``chr start end GERP_NS GERP_RS phastCons phyloP``).
* ``add_constraint_to_vep`` / ``add_constraint_to_snpeff``: join the functional annotation and the constraint
  scores by position into ``results/dataset/{type}/chr<N>_annotated.tsv``.
* ``derive_impute_means`` (``data_preparation.smk``): compute the mean of every column that is imputed by its
  mean, over all simulated variants (``results/dataset/imputation_dict.txt``).
* ``prepare_data``: turn each annotated table into model input as configured in
  ``annot_processing_config.tsv`` and ``annot_combination_config.tsv``: impute missing values, add
  missing-value indicator columns, one-hot encode categorical columns, add interaction terms, and store the
  result as a sparse matrix. The label (0 derived, 1 simulated) and the metadata columns go to a separate file.
* ``column_analysis``: optional quality-control tables on the relevance and correlation of the columns.

**Output** per type and chromosome: ``chr<N>.npz`` (sparse matrix), ``chr<N>.npz.meta.csv.gz`` (label and
metadata) and ``chr<N>.npz.columns.csv`` (column names), all in ``results/dataset/{type}/``.

---

Step 7: Train and test the model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: Train a logistic-regression classifier (scikit-learn, L2 regularization, standardized features)
that separates derived from simulated variants, and measure how well it does so on held-out data.

**Input**: the ``.npz`` files of the chromosomes in ``chromosomes.train``. They are loaded into memory together.

**Rules** (``train_test_model.smk``):

* ``fold_data``: merge the training chromosomes and split them into ``model.n_folds`` stratified folds
  (``results/dataset/fold_<i>.npz``).
* ``train_model``: one job per fold. Trains a model for every combination of ``test_params.c`` and
  ``test_params.max_iter`` on the other folds and tests it on the held-out fold. Writes the model, its weights,
  a statistics file (confusion matrix, classification report, ROC-AUC) and the predictions.
* ``evaluate_models``: summarizes the ROC-AUC per parameter combination over the folds
  (``model_evaluation_summary.tsv``) and writes the best combination to ``best_parameters.json``.
* ``final_model``: trains the final model on all folds with ``final_params``. These are taken from the
  configuration, **not** from the cross-validation, so check ``best_parameters.json`` and update
  ``model.final_params`` if needed.

**Output** (``results/model/<subset>/``, ``All`` by default): ``full.mod.pickle``, ``full.scaler.pickle``,
``full.mod.weights.csv``, ``model_evaluation_summary.tsv``, ``best_parameters.json`` and the per-fold files.

---

Step 8: Score variants
~~~~~~~~~~~~~~~~~~~~~~

**Purpose**: Score every possible SNP of the chromosomes in ``chromosomes.score`` and convert the scores to
PHRED scale.

**Rules** (``score_variants.smk``):

1. ``generate_all_variants`` (checkpoint): write every possible substitution per chromosome in blocks of
   ``parallelization.whole_genome_positions_per_file`` positions.
2. ``run_genome_vep`` / ``process_genome_vep`` (or the SnpEff equivalents): annotate all variants.
3. ``intersect_genomewide``: add the constraint scores.
4. ``prepare_whole_genome``: convert to the same sparse format and columns as the training data.
5. ``score_variants``: standardize with the saved scaler and compute the model's predicted probability of the
   simulated class, the **RAW score**.
6. ``sort_raw_scores``, ``count_positions``, ``assign_phred_scores``: sort the RAW scores in descending order
   and convert the rank to a PHRED-like score:

   .. code-block:: text

      PHRED = -10 * log10(rank / total)        (rank 1 = highest RAW score)

   so PHRED 10 means the variant is among the 10% highest-scoring, PHRED 20 among the top 1%, PHRED 30 among
   the top 0.1%.
7. ``format_cadd_scores`` / ``index_cadd_scores``: sort by position, compress with bgzip and index with
   tabix. ``summarize_cadd_scores`` writes ``scoring_summary.txt``.

**Output**: ``results/cadd_scores/chr<N>.tsv.gz`` with index ``.tbi``, and ``results/cadd_scores/scoring_summary.txt``.

---

Parallelization Strategy
------------------------

* **Per chromosome**: most rules run once per chromosome.
* **Per alignment file**: the first steps of the ancestor chain run once for each file of the input alignment.
* **Per chunk and block**: GERP and phast run per alignment chunk (``n_chunks`` per chromosome), genome-wide
  scoring per block of positions.
* **Per fold**: cross-validation trains one job per fold.
* **Grouped jobs**: many short rules are bundled into one SLURM job (``groups`` in the cluster profile) so
  that thousands of tiny jobs are not submitted separately. See :doc:`HPC_SETUP`.
* **Checkpoints**: ``split_alignment`` and ``generate_all_variants`` decide at run time how many chunks or
  blocks exist, so the job graph grows while the workflow runs.

Resources
---------

Memory, threads and time are set per rule in ``config/resources.yaml`` (see :doc:`configuration`), not on this
page: requirements depend on genome size, the number of species and the number of chromosomes you train on.
Memory is the limiting factor for the largest chromosomes. Measured examples for the pig genome with the
44-species alignment (largest chromosome, chr1):

* sorting the alignment (``maf_sorter``): about 78 GB;
* ``prepare_data``: about 16 GB for one 0.9 GB annotated table (8.8M variants), about 40 minutes;
* ``combine_constraint``: more than 32 GB (it ran out of memory at that size for chr1).

The model stage holds all training chromosomes in memory at once. Reduce ``chromosomes.train`` if it does not
fit.

Checkpointing, Resume and Reruns
--------------------------------

Snakemake records progress on disk. If a run stops, start it again with the same command and it continues with
the missing files:

.. code-block:: bash

   snakemake --use-conda --use-singularity --cores 16 --configfile config/my_run.yaml -- <target files>

Run in stages by giving the output of the stage you want as target, for example:

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Stage
     - Target
   * - Ancestor
     - ``results/ancestral_seq/<name_ancestor>/chr<N>.fa``
   * - Derived / simulated variants
     - ``results/derived_variants/singletons/chr<N>.vcf``, ``results/simulated_variants/trimmed_snps/chr<N>.vcf``
   * - Annotated tables
     - ``results/dataset/{derived,simulated}/chr<N>_annotated.tsv``
   * - Model input
     - ``results/dataset/{derived,simulated}/chr<N>.npz``
   * - Cross-validation
     - ``results/model/All/model_evaluation_summary.tsv``
   * - Final model
     - ``results/model/All/full.mod.pickle``
   * - Scores
     - ``results/cadd_scores/chr<N>.tsv.gz``, ``results/cadd_scores/scoring_summary.txt``

Force a rerun
~~~~~~~~~~~~~

.. code-block:: bash

   # Rerun the annotation join and everything that depends on it
   snakemake ... --forcerun add_constraint_to_vep -- <target files>

   # Rerun only model training (and what follows)
   snakemake ... --forcerun train_model -- <target files>

When does a rule rerun?
~~~~~~~~~~~~~~~~~~~~~~~

A rule reruns when one of its declared input files is newer than its outputs, including the script that
implements it. A change to a script therefore reruns that rule and **everything downstream**. Always check a
dry run (``snakemake -n``) before submitting a large run. With the cluster profile's
``rerun-triggers: input`` setting, changes to a rule's shell command, to ``resources.yaml`` or to the
configuration do not trigger reruns on their own; see :doc:`HPC_SETUP`.

See Also
--------

* :doc:`configuration` - configure pipeline parameters
* :doc:`output_data` - what the output files contain
* :doc:`HPC_SETUP` - run on a SLURM cluster
