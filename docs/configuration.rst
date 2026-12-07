Configuration
=============

This page describes every setting of the omniCADD configuration. The authoritative, commented template is
``config/config.default.yaml``; this page explains what each key does and which ones the workflow
actually reads.

Configuration Files
-------------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - File
     - Purpose
   * - ``config/config.default.yaml``
     - Commented template with all options. Copy it and edit your copy.
   * - ``config/config.yaml``
     - Small test configuration. Used only when you pass no ``--configfile``.
   * - ``config/config_refs.default.yaml``
     - Reference-data paths with a ``{{OMNICADD_REF_DATA}}`` placeholder (see `Reference data paths`_).
   * - ``config/resources.yaml``
     - Memory, threads and time per rule (template: ``config/resources.default.yaml``). See `Resources`_.
   * - ``config/annot_processing_config.tsv``
     - How each annotation column is typed, imputed and scaled for the model.
   * - ``config/annot_combination_config.tsv``
     - Which interaction terms (products of columns) are added to the model dataset.
   * - ``config/slurm/template/``
     - SLURM profile template for cluster runs, see :doc:`HPC_SETUP`.
   * - ``.tests/config/``
     - Example run configurations used by the test suite (limited and standard data tier).

How the configuration is loaded
-------------------------------

.. code-block:: bash

   snakemake --configfile config/my_run.yaml ...

If you pass no ``--configfile``, the workflow loads ``config/config.yaml`` (the small test
configuration). The reference-paths file is ``config/config_refs.yaml`` unless your config sets a
top-level ``references:`` key pointing elsewhere.

.. warning::

   **Data tier presets override your settings.** If the configuration contains ``data_tier`` and its
   value is ``standard`` or ``limited``, the matching block under ``profiles:`` is deep-merged into the
   configuration and its values **replace** whatever you set for the same keys (for example
   ``annotation.variant_annotator`` and ``ancestral_sequence.source``). ``config.default.yaml`` ships
   with ``data_tier: "limited"``. When you configure everything explicitly, set ``data_tier: "custom"``
   (or remove the key); then no preset is applied. See :doc:`DATA_TIERS` for what the presets contain.

Containers
----------

.. code-block:: yaml

   containers:
     augustus: "docker://quay.io/biocontainers/augustus:3.5.0--pl5321h9f8466b_5"
     snpeff:   "docker://biocontainers/snpeff:v5.1.0_cv1"
     maftools: "docker://juliahoglund/maftools:latest"
     gerp:     "docker://juliahoglund/gerp:2.1"
     phast:    "docker://juliahoglund/phast:1.9.7"
     vep:      "docker://ensemblorg/ensembl-vep:release_111.0"

A map from tool name to image. Rules look up their image with ``config.get("containers", {}).get(<tool>)``.
**A missing entry is not an error**: the rule then runs without a container and fails because the tool
is not installed. Keep all six entries. Containers run through Apptainer/Singularity, see
:doc:`HPC_SETUP`.

Species and chromosomes
-----------------------

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Key
     - Default
     - Meaning
   * - ``species_name``
     - ``sus_scrofa``
     - Species of interest. Must equal the species label used in the alignment (lowercase,
       ``genus_species``); it is also the reference species for GERP and alignment processing.
   * - ``genome_version``
     - ``Sscrofa11.1``
     - Assembly name, used in file names and annotation databases.
   * - ``chromosomes.karyotype``
     - ``1 .. 18, X``
     - All chromosomes processed by the per-chromosome rules (ancestor, variants, annotation,
       conservation).
   * - ``chromosomes.autosomes``
     - ``['18']`` (test value)
     - Autosomes whose derived variants are merged (rule ``merge_by_chr``). Set this to your real
       autosome list.
   * - ``chromosomes.train``
     - ``1 .. 5``
     - Chromosomes whose variants train the model. **All of them are held in memory at once** when the
       folds are created, so this is the main lever for memory use in the model stage.
   * - ``chromosomes.score``
     - ``1 .. 5``
     - Chromosomes that receive genome-wide CADD scores.
   * - ``chromosomes.naming.*``
     - -
     - ``convention``, ``include_scaffolds`` and ``standardize`` are present in the template but are
       **not read by the current rules** (reserved).

Preprocessing
-------------

.. list-table::
   :header-rows: 1
   :widths: 40 15 45

   * - Key
     - Default
     - Meaning
   * - ``preprocessing.reference_genome.needs_formatting``
     - ``false``
     - Linearize a multi-line FASTA.
   * - ``preprocessing.reference_genome.needs_filtering``
     - ``false``
     - Remove scaffolds not in the chromosome list.
   * - ``preprocessing.reference_genome.needs_indexing``
     - ``true``
     - Create the FASTA index (``.fai``).
   * - ``preprocessing.population_vcf.needs_processing``
     - ``false``
     - Run the population-VCF preprocessing rules.
   * - ``preprocessing.population_vcf.chromosome_prefix``
     - ``chr``
     - Not read by the current rules.

The preprocessing rules are included in the workflow only if at least one of the ``needs_*`` flags is true.

Gene annotation
---------------

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Key
     - Default
     - Meaning
   * - ``gene_annotation.source``
     - ``augustus``
     - ``gff``, ``gtf``, ``augustus`` or ``none``. Where gene models come from.
   * - ``gene_annotation.gff`` / ``.gtf``
     - paths
     - Existing annotation files (used when ``source`` is ``gff`` or ``gtf``).
   * - ``gene_annotation.predict_genes``
     - ``true``
     - Include the Augustus gene-prediction rules.
   * - ``gene_annotation.augustus.*``
     - -
     - ``species_model`` / ``species`` (training set, e.g. ``human``), ``output_format``, ``parameters``.
   * - ``gene_annotation.convert_gff_to_gtf``
     - ``false``
     - Convert GFF to GTF when only GFF is available.
   * - ``gene_annotation.ancestral_mode``
     - -
     - Not read by the current rules.

Ancestral sequence
------------------

.. code-block:: yaml

   ancestral_sequence:
     source: "alignment"     # which ancestor-generation path is used
     alignment:
       enabled: true
       alignments:
         44_mammals.epo:     # an arbitrary name, selected by mark_ancestor.ancestral_alignment
           path: 'resources/alignment/'
           type: 'maf.gz'
           clean_maf: true
           ancestral_label: "Ancestor_Pig_Cow"
           species_order: "sus_scrofa,bos_taurus,..."
           exclude_patterns: [ "scaffold", "epo.Y" ]
           name_species_interest: "sus_scrofa"
           chrom_prefix: "chr"

``ancestral_sequence.source``
   ``alignment`` (the standard path, described here), ``reconstruct`` (align an ancestral FASTA to the
   reference, see ``ancestral_sequence.reconstruct``) or ``outgroup`` (use a related species,
   ``ancestral_sequence.outgroup.species``). The ``build_alignment`` section (minimap2) belongs to the
   alignment-free *limited* workflow, see :doc:`BUILD_ALIGNMENT_WORKFLOW`.

Per alignment (``ancestral_sequence.alignment.alignments.<name>``):

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Key
     - Meaning
   * - ``path``, ``type``
     - Folder and file type of the MAF files (for example ``maf.gz``).
   * - ``clean_maf``
     - Remove ambiguous nucleotides from the alignment first (rule ``clean_ambiguous``).
   * - ``species_order``
     - Comma-separated species names, **reference species first**. These must be the exact lowercase names in
       the MAF files. ``mafRowOrderer`` removes species that are **not** in this list, so list every
       species you want kept for the conservation analysis. Do **not** list ``ancestral_sequences``: the
       ancestor row is created by ``mark_ancestor`` and inserted right after the reference species
       automatically (``get_species_order()``).
   * - ``ancestral_label``
     - Not read by the current rules; the ancestor name comes from ``mark_ancestor.name_ancestor``.
       Keep the two equal.
   * - ``exclude_patterns``
     - Alignment files whose name contains one of these strings are skipped (for example scaffolds).
   * - ``name_species_interest``
     - Label of the species of interest as it appears in the alignment sequence names.
   * - ``chrom_prefix``
     - Chromosome prefix used in the alignment sequence names.

``mark_ancestor`` selects and names the ancestor:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Key
     - Meaning
   * - ``ancestral_alignment``
     - Name of the entry under ``alignments`` to use.
   * - ``name_ancestor``
     - Name given to the marked ancestor (for example ``Ancestor_Pig_Cow``). It is also the folder name in
       ``results/ancestral_seq/<name_ancestor>/``.
   * - ``sp1_tree_ab``, ``sp2_tree_ab``
     - Short species codes as they appear in the alignment's own tree (the ``# tree:`` lines of the EPO
       MAF), for example ``Sscr`` and ``Btau``. The ancestor is the last common ancestor of these two
       species.
   * - ``reference_genome``
     - Reference genome FASTA.

How the ancestor is marked: in every alignment block, the ancestor row that matches the common ancestor
of ``sp1`` and ``sp2`` is renamed to ``name_ancestor``; **all other** ``ancestral_sequences.*`` rows of
the block are dropped. Blocks that do not contain both species get no ancestor row.

Variant generation
------------------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Key
     - Meaning
   * - ``generate_variants.reference_genome_wildcard``
     - Per-chromosome reference FASTA; must contain ``{chr}``.
   * - ``generate_variants.population_vcf``
     - Per-chromosome population VCF; must contain ``{chr}``.
   * - ``generate_variants.derive.frequency_threshold``
     - Minimum alternative-allele frequency (default ``0.9``) for a variant to count as fixed and be
       compared against the ancestor.
   * - ``generate_variants.simulate.overestimation_factor``
     - Factor by which the simulated mutation rates are scaled up (default ``5``) so that enough
       variants can be drawn.

Variant annotation
------------------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Key
     - Meaning
   * - ``annotation.variant_annotator``
     - ``vep``, ``snpeff`` or ``both``. Chooses which functional annotation rules run. Remember that a
       ``data_tier`` preset may override it.
   * - ``annotation.vep.enabled``
     - Include the VEP rules.
   * - ``annotation.vep.cache.directory``
     - Directory of the VEP cache (an environment variable such as ``$VEP_CACHE`` or an absolute path). The
       directory must be visible inside the container (bind mount).
   * - ``annotation.vep.cache.should_install`` / ``install_params``
     - Download the cache automatically (arguments for ``vep_install``), if ``true``.
   * - ``annotation.vep.options``
     - Extra VEP options (default ``--everything --fork 2``).
   * - ``annotation.snpeff.*``
     - ``enabled``, ``database`` (``exists``, ``name``, ``path``), ``build`` (``annotation_format``,
       ``genome_fasta``, ``config_file``) and ``run`` (``options``, ``output_format``). The database is built
       from your GFF/GTF when ``database.exists`` is false.
   * - ``annotation.sift.*``
     - Placeholder for SIFT4G scoring; not implemented yet.
   * - ``annotation.grantham_matrix``
     - Amino-acid substitution matrix used by the VEP processing step.

Conservation
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Key
     - Meaning
   * - ``annotation.conservation.gerp.enabled``
     - Compute GERP scores.
   * - ``annotation.conservation.gerp.alignment``
     - Not read by the current rules (the alignment comes from ``mark_ancestor.ancestral_alignment``).
   * - ``annotation.conservation.gerp.n_chunks``
     - Number of chunks each chromosome's alignment is split into for parallel scoring (default ``30``).
       More chunks mean smaller jobs but more of them.
   * - ``annotation.conservation.gerp.tree``
     - Neutral tree for ``gerpcol``: a Newick file whose leaf names equal the species labels of the alignment and whose
       **branch lengths are neutral substitutions per site** (total length about 1.0 for the 44-mammal tree). GERP uses the
       lengths as given, so a tree on another scale (for example in million years) must be rescaled first; see
       :doc:`input_data` ("Which tree GERP needs").
   * - ``annotation.conservation.phast.enabled``, ``phastCons``, ``phyloP``
     - Switch phastCons and phyloP on or off.
   * - ``annotation.conservation.phast.tree``
     - Tree for ``phyloFit`` / phastCons / phyloP: a Newick string or, for large trees, a file path. ``phyloFit`` estimates
       the branch lengths itself, so only the topology matters here.
   * - ``annotation.conservation.phast.train_precision``
     - ``phyloFit`` precision (``HIGH``, ``MED`` or ``LOW``).
   * - ``annotation.conservation.phast.phastCons_params`` / ``phyloP_params``
     - Command-line parameters passed through to the tools.
   * - ``annotation.conservation.phast.tree_species``
     - Not read by the current rules.

The per-chunk GERP, phastCons and phyloP scores are combined into one table per chromosome
(``results/annotation/constraint/constraint_chr<N>.bed``) and then joined to the VEP or SnpEff
annotations (``add_constraint_to_vep`` / ``add_constraint_to_snpeff``).

Annotation processing
---------------------

.. code-block:: yaml

   annotation_config:
     processing:   "config/annot_processing_config.tsv"
     interactions: "config/annot_combination_config.tsv"

``annot_processing_config.tsv``
   Tab-separated; one row per column of the annotated dataset. Columns: ``type`` (pandas type),
   ``isMetadata`` (not used by the model), ``missingIndicator`` (add an ``IND_<name>`` column),
   ``impute`` (a number, ``Mean`` of the simulated variants, or ``None``) and, for categorical columns,
   ``remap`` / ``checkCategories``. The header at the top of the file documents every field. Every column
   of the data must have a row; an unknown column is an error.

``annot_combination_config.tsv``
   Tab-separated with the header ``Name  A_cols  B_cols``. Each row creates interaction terms for every
   combination of a column from ``A_cols`` and one from ``B_cols`` (comma-separated lists). The default
   file builds the reference-allele by alternative-allele interactions.

Summary report
--------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Key
     - Meaning
   * - ``stats_report.enabled``
     - Not read by the current rules. The report is built when its output
       (``results/visualisation/stats_report.html``) is requested, which ``rule all`` does.
   * - ``stats_report.annotation``
     - Add gene coverage of the ancestor to the report. The workflow compares this value with the string
       ``"True"``: write ``annotation: "True"`` **in quotes**; an unquoted YAML ``true`` does not enable
       it. When enabled, ``stats_report.gff`` (annotation file) and ``stats_report.prefix`` are also required.
   * - ``stats_report.tree``
     - Species tree (Newick) drawn in the report.
   * - ``stats_report.ingroup`` / ``outgroup``
     - Species names used to mark the ingroup and outgroup in the tree figure.

Model
-----

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Key
     - Default
     - Meaning
   * - ``model.n_folds``
     - ``10``
     - Number of stratified cross-validation folds.
   * - ``model.test_params.c``
     - ``[0.1, 1.0, 10.0]``
     - Inverse regularization strengths tried in cross-validation. One model is trained for every
       value on every fold.
   * - ``model.test_params.max_iter``
     - ``[100]``
     - Maximum iterations of the solver in cross-validation.
   * - ``model.final_params.c`` / ``max_iter``
     - ``10.0`` / ``100``
     - Parameters of the final model, trained on all folds. These are **not** chosen automatically
       from the cross-validation: look at ``results/model/All/best_parameters.json`` and update them.
   * - ``model.column_subsets``
     - ``All``
     - Named column subsets. ``All`` uses every column; any other name must map to a list of columns.

Model outputs are written to ``results/model/<subset>/``; see :doc:`output_data`.

Parallelization
---------------

``parallelization.whole_genome_positions_per_file`` (default ``500000``) is the block size used when all
possible substitutions are generated for genome-wide scoring. ``alignment_positions_per_file``,
``alignment_chunks`` and ``dataset_memory_mb`` are not read by the current rules; the number of alignment
chunks is set by ``annotation.conservation.gerp.n_chunks``.

Reference data paths
--------------------

``config/config_refs.default.yaml`` collects paths to reference data. The placeholder
``{{OMNICADD_REF_DATA}}`` is replaced by the value of the environment variable ``OMNICADD_REF_DATA``
(or, if unset, by the ``OMNICADD_REF_DATA`` entry in that file, default ``resources``), so that the same
file works on any machine:

.. code-block:: bash

   export OMNICADD_REF_DATA=/data/omnicadd/resources

Resources
---------

Memory, threads and time of each rule are set in ``config/resources.yaml`` (template:
``resources.default.yaml``) and read by ``get_resource(<rule>, <key>)``.

.. code-block:: yaml

   default_resources:      # used by every rule without its own entry
     threads: 1
     time: "04:00:00"
     mem_mb: 8192

   maf_sorter:             # an entry per rule; only list rules that differ
     mem_mb: 98304
     threads: 4
     time: "12:00:00"

Points to remember:

- A rule without an entry gets the defaults, which is rarely enough for the large chromosomes.
- Many rules ask for more memory and time on each retry (scaled by the attempt number).
- In a cluster profile, ``set-resources`` **overrides** a rule's own ``mem_mb`` and switches that retry
  scaling off. See :doc:`HPC_SETUP` for how to measure real usage and size the entries.

Validating a configuration
--------------------------

.. code-block:: bash

   # Does the config parse and does the DAG build? Read the job table.
   snakemake --configfile config/my_run.yaml -n -- <target files>

   # Style and common mistakes in the rule files
   snakemake --configfile config/my_run.yaml --lint

The dry run prints, for every job, the reason it will run. Read the job table at the top: if you only
changed a model setting and alignment or GERP jobs appear in it, an input file of those rules has
changed and they will be recomputed.

Example
-------

A minimal explicit configuration for a species with an existing EPO alignment, VEP annotation and
cross-validated model (all other settings keep their defaults from the template):

.. code-block:: yaml

   data_tier: "custom"            # use exactly what is written below
   species_name: "sus_scrofa"
   genome_version: "Sscrofa11.1"

   containers:                    # all six entries, see above
     augustus: "docker://quay.io/biocontainers/augustus:3.5.0--pl5321h9f8466b_5"
     snpeff:   "docker://biocontainers/snpeff:v5.1.0_cv1"
     maftools: "docker://juliahoglund/maftools:latest"
     gerp:     "docker://juliahoglund/gerp:2.1"
     phast:    "docker://juliahoglund/phast:1.9.7"
     vep:      "docker://ensemblorg/ensembl-vep:release_111.0"

   chromosomes:
     autosomes: [ '1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18' ]
     karyotype: [ '1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', 'X' ]
     train: [ '1', '2', '3', '4', '5' ]
     score: [ '1', '2', '3', '4', '5' ]

   ancestral_sequence:
     source: "alignment"
     alignment:
       enabled: true
       alignments:
         44_mammals.epo:
           path: 'resources/alignment/44_mammals.epo/'
           type: 'maf.gz'
           clean_maf: true
           ancestral_label: "Ancestor_Pig_Cow"
           species_order: "sus_scrofa,bos_taurus,ovis_aries,homo_sapiens,mus_musculus"
           exclude_patterns: [ "scaffold", "epo.Y" ]
           name_species_interest: "sus_scrofa"
           chrom_prefix: ""

   mark_ancestor:
     ancestral_alignment: "44_mammals.epo"
     name_ancestor: "Ancestor_Pig_Cow"
     sp1_tree_ab: "Sscr"
     sp2_tree_ab: "Btau"
     reference_genome: "resources/genome/Sus_scrofa_ref.fa"

   generate_variants:
     reference_genome_wildcard: "resources/genome/Sus_scrofa.Sscrofa11.1.dna.primary_assembly.{chr}.fa"
     population_vcf: "resources/pop-level-VCF/chr{chr}.vcf.gz"

   annotation:
     variant_annotator: "vep"
     vep:
       enabled: true
       cache: { directory: "/path/to/vep_cache", should_install: false }
     conservation:
       gerp: { enabled: true, n_chunks: 30, tree: "resources/tree_44_mammals.nwk" }
       phast: { enabled: true, phastCons: true, phyloP: true, tree: "resources/tree_44_mammals.nwk" }

   annotation_config:
     processing: "config/annot_processing_config.tsv"
     interactions: "config/annot_combination_config.tsv"

   model:
     n_folds: 10
     test_params: { c: [0.1, 1.0, 10.0], max_iter: [100] }
     final_params: { c: 10.0, max_iter: 100 }
     column_subsets: { All: "SPECIAL KEY, uses all columns" }

Complete, working run configurations are ``.tests/config/config_standard.yaml`` (every option, with test data) and
``config/config.default.yaml`` (all options with defaults).
The tree files must use the same species labels as the alignment (the lowercase ``genus_species`` names);
``workflow/scripts/utilities/rename_tree_species.py`` converts the Ensembl tree labels.
