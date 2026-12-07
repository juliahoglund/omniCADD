Output Data
===========

This page describes the files omniCADD writes and how to use them. How they are produced is described in
:doc:`workflow`.

Output Directory Structure
---------------------------

Everything is written below ``results/``:

.. code-block:: text

   results/
   ├── cadd_scores/            # FINAL: genome-wide CADD scores (bgzip + tabix)
   ├── model/                  # Trained model, scaler, weights, cross-validation results
   ├── dataset/                # Annotated variant tables, sparse model input, folds, imputation means
   ├── annotation/             # VEP / SnpEff tables, per-chunk GERP and phast scores, constraint tables
   ├── derived_variants/       # Derived variants (label 0)
   ├── simulated_variants/     # Simulated variants (label 1)
   ├── ancestral_seq/          # Ancestral sequence per chromosome
   ├── processed_population_frequency/   # Population allele frequencies
   ├── alignment/              # Alignment intermediates (large) and conservation chunks
   ├── whole_genome_variants/, whole_genome_annotations/, whole_genome_scores/
   │                           # Intermediates of genome-wide scoring
   ├── gene_prediction/        # Augustus gene models (if gene prediction is enabled)
   ├── visualisation/          # Summary report
   ├── summary/                # Per-chromosome summary reports (gene prediction mode)
   ├── figures/                # Quality-control tables
   └── logs/<rule>/            # One log folder per rule

On a cluster, ``slurm/`` (job output files) and ``.snakemake/`` (Snakemake bookkeeping) are created in the
pipeline directory as well, see :doc:`HPC_SETUP`.

Primary Output: CADD Scores
----------------------------

Location
~~~~~~~~

``results/cadd_scores/chr<N>.tsv.gz`` with a tabix index ``chr<N>.tsv.gz.tbi``, one file per chromosome in
``chromosomes.score``. ``results/cadd_scores/scoring_summary.txt`` lists the files and the number of variants.

Format
~~~~~~

Tab-separated, bgzip-compressed, sorted by position and indexed with ``tabix -s1 -b2 -e2``. The first line
is a header that starts with ``#`` (the values below are illustrative):

.. code-block:: text

   #Chrom  Pos      Ref  Alt  RAW         PHRED
   1       1000000  A    G    0.31264820  12.50417093
   1       1000001  A    C    0.18823901  8.20331215

Columns:

* ``Chrom``: chromosome, as named in your reference (for example ``1``)
* ``Pos``: position (1-based)
* ``Ref``, ``Alt``: reference and alternative allele
* ``RAW``: the model's predicted probability that the variant belongs to the simulated class
* ``PHRED``: rank-based score derived from ``RAW`` (below)

PHRED score interpretation
~~~~~~~~~~~~~~~~~~~~~~~~~~

Variants are ranked by ``RAW`` over **all possible SNPs of the scored chromosomes**, highest first, and
converted with

.. code-block:: text

   PHRED = -10 * log10(rank / total)          (rank 1 = highest RAW score)

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - PHRED
     - Share of all possible SNPs with an equal or higher score
     - Reading
   * - 10
     - 10 %
     - Top decile of the genome
   * - 20
     - 1 %
     - Top percent
   * - 30
     - 0.1 %
     - Top per mille
   * - 40
     - 0.01 %
     - Among the very highest scores

A PHRED score is a **relative rank within this species' own genome-wide set**. It is not an absolute
probability, and thresholds are not comparable between species or between different trained models.
Because ranks are taken over the chromosomes you scored (``chromosomes.score``), score all chromosomes you
want to compare in one run.

Using CADD Scores
-----------------

Query specific variants
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   # Single position (use the chromosome name exactly as in the file)
   tabix results/cadd_scores/chr1.tsv.gz 1:1000000-1000000

   # Region
   tabix results/cadd_scores/chr1.tsv.gz 1:1000000-2000000

   # Several regions from a BED file
   tabix -R regions.bed results/cadd_scores/chr1.tsv.gz

Filter by score threshold
~~~~~~~~~~~~~~~~~~~~~~~~~

PHRED is the 6th column, and the first line is a header:

.. code-block:: bash

   # Variants in the top 1 % (PHRED >= 20)
   zcat results/cadd_scores/chr1.tsv.gz | awk '!/^#/ && $6 >= 20' > top1pct.tsv

   # Count variants above several thresholds
   for t in 10 20 30; do
       n=$(zcat results/cadd_scores/chr*.tsv.gz | awk -v t=$t '!/^#/ && $6 >= t' | wc -l)
       echo "PHRED >= $t: $n variants"
   done

Annotate a VCF
~~~~~~~~~~~~~~

.. code-block:: bash

   echo '##INFO=<ID=CADD,Number=1,Type=Float,Description="omniCADD PHRED score">' > header.txt

   # '-' skips the RAW column; chromosome names must match between the VCF and the score file
   bcftools annotate -a results/cadd_scores/chr1.tsv.gz \
       -c CHROM,POS,REF,ALT,-,CADD \
       -h header.txt \
       input.vcf.gz -Oz -o annotated.vcf.gz

Score distribution
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   zcat results/cadd_scores/chr*.tsv.gz | awk '!/^#/ {printf "%d\n", $6}' | sort -n | uniq -c

Intermediate Outputs
--------------------

Ancestral sequences
~~~~~~~~~~~~~~~~~~~

``results/ancestral_seq/<name_ancestor>/chr<N>.fa``: one FASTA file per chromosome with the ancestral
sequence in reference coordinates. Used to derive and to simulate variants.

Sorted alignments
~~~~~~~~~~~~~~~~~

``results/alignment/sorted/chr<N>.maf.lz4``: the processed multi-species alignment per chromosome, with the
marked ancestor row, lz4-compressed. Read it with ``lz4 -dc``. It is the input of the ancestor extraction
and of the conservation analysis. ``results/alignment/`` also holds the intermediates of every processing
step; they are large (see `Data retention`_).

Derived variants
~~~~~~~~~~~~~~~~

``results/derived_variants/``: ``raw/chr<N>.vcf`` (all derived variants), ``singletons/chr<N>.vcf`` (isolated
SNPs, **used for training**) and ``series/chr<N>.vcf`` (adjacent SNPs). Allele frequencies are in
``results/processed_population_frequency/chr<N>.frq``.

Simulated variants
~~~~~~~~~~~~~~~~~~

``results/simulated_variants/``: ``params.pckl`` (the mutation model), ``raw_snps/``, ``filtered_snps/`` and
``trimmed_snps/chr<N>.vcf`` (**used for training**). Quality-control logs are written to
``results/visualisation/``.

Annotations
~~~~~~~~~~~

.. code-block:: text

   results/annotation/vep/{derived,simulated}/chr<N>_vep.tsv         # functional annotation (VEP)
   results/annotation/snpeff/{derived,simulated}/chr<N>_snpeff.tsv   # functional annotation (SnpEff)
   results/annotation/gerp/chr<N>/chr<N>-<part>.rates.parsed          # GERP per chunk
   results/annotation/phast/{phastCons,phyloP}/chr<N>/chr<N>-<part>.<tool>.bed   # per chunk
   results/annotation/constraint/constraint_chr<N>.bed               # all conservation scores per position

``constraint_chr<N>.bed`` is a space-separated table with the columns
``chr start end GERP_NS GERP_RS phastCons phyloP``, one row per aligned reference position.

Annotated variant tables
~~~~~~~~~~~~~~~~~~~~~~~~

``results/dataset/{derived,simulated}/chr<N>_annotated.tsv``: tab-separated, one row per variant, with all
functional annotation columns and the four conservation scores. This is the table that is turned into model
input.

Model input
~~~~~~~~~~~

Per type and chromosome, three files in ``results/dataset/{derived,simulated}/``:

* ``chr<N>.npz``: sparse feature matrix (variants x features), written with ``scipy.sparse.save_npz``
* ``chr<N>.npz.meta.csv.gz``: the label ``y`` (0 derived, 1 simulated) and the metadata columns, same row
  order as the matrix
* ``chr<N>.npz.columns.csv``: the feature names, one comma-separated line

.. code-block:: python

   import pandas as pd
   from scipy.sparse import load_npz

   prefix = "results/dataset/derived/chr1"
   X = load_npz(prefix + ".npz")                                   # scipy CSR matrix
   meta = pd.read_csv(prefix + ".npz.meta.csv.gz", na_values=["-"])
   columns = open(prefix + ".npz.columns.csv").read().strip().split(",")

``results/dataset/imputation_dict.txt`` holds the column means used for imputation as a Python dictionary
(``ast.literal_eval`` reads it). Keep it: genome-wide scoring must use exactly the same values.
``results/dataset/fold_<i>.npz`` (with ``.meta.csv.gz`` and ``.columns.csv``) are the cross-validation folds.

Model Output
------------

``results/model/<subset>/`` (``All`` unless you define ``model.column_subsets``):

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - File
     - Content
   * - ``full.mod.pickle``
     - The final scikit-learn ``LogisticRegression`` (Python pickle)
   * - ``full.scaler.pickle``
     - The ``StandardScaler`` fitted on the training data (Python pickle)
   * - ``full.mod.weights.csv``
     - Feature weights, columns ``name,weight``
   * - ``fold_<i>_<C>C_<iter>iter.mod.pickle`` ``.weights.csv``
     - Model and weights for each cross-validation fold and parameter combination
   * - ``fold_<i>_<C>C_<iter>iter.mod.stats.txt``
     - Confusion matrix, classification report and ROC-AUC on the held-out fold
   * - ``fold_<i>_<C>C_<iter>iter.mod.pred.csv.gz``
     - Held-out predictions: ``y_true``, ``y_pred``, ``y_pred_prob``
   * - ``model_evaluation_summary.tsv``
     - ROC-AUC per parameter combination, mean and spread over the folds
   * - ``best_parameters.json``
     - Best combination by mean ROC-AUC: ``c``, ``max_iter``, ``mean_auc``, ``std_auc``

Load the final model:

.. code-block:: python

   import pickle

   with open("results/model/All/full.mod.pickle", "rb") as f:
       model = pickle.load(f)
   with open("results/model/All/full.scaler.pickle", "rb") as f:
       scaler = pickle.load(f)

   probability = model.predict_proba(scaler.transform(X))[:, 1]   # X as loaded above

Reading the results
~~~~~~~~~~~~~~~~~~~

* **ROC-AUC** in ``model_evaluation_summary.tsv`` and the ``.stats.txt`` files measures how well the model
  separates derived from simulated variants on data it did not train on. Compare parameter combinations by
  it. Note that the task is not "pathogenic versus benign": a good AUC means the model learned the difference
  between real and unselected mutations.
* **Final parameters**: ``final_model`` uses ``model.final_params`` from the configuration. If
  ``best_parameters.json`` differs, update the configuration and rerun ``final_model``.
* **Weights** (``full.mod.weights.csv``): features are scaled to unit variance, so weights of different
  features are comparable. A positive weight raises the predicted probability of the simulated, "unselected"
  class. Large absolute weights mark the features that matter most.

Reports and Quality Control
---------------------------

* ``results/visualisation/stats_report.html``: the summary report (open it in a browser, or copy it from the
  cluster with ``scp``). It describes the ancestor node, the distribution of simulated and derived variants
  over the genome, ancestor coverage, variant counts and mutation types.
* ``results/figures/column_analysis/``: tables on the relevance and correlation of the annotation columns
  (``relevance.tsv`` and ``*_corr.tsv``).
* ``results/gene_prediction/``: Augustus gene models and quality reports, if gene prediction is enabled.
* ``results/logs/<rule>/``: log of every job. On a cluster, see :doc:`HPC_SETUP` for finding the job output.

File Sizes
----------

Sizes depend strongly on the genome, the number of variants and the alignment. Measured on the domestic pig
(Sscrofa11.1, largest chromosome chr1, 44-species alignment):

.. list-table::
   :header-rows: 1

   * - File
     - Size
   * - ``dataset/derived/chr1_annotated.tsv``
     - 0.9 GB (8.8 million variants)
   * - ``dataset/simulated/chr1_annotated.tsv``
     - 0.8 GB (8.1 million variants)

Plan for several hundred GB in total: the alignment intermediates and the genome-wide scoring intermediates
are the largest.

Data retention
--------------

Keep
~~~~

* ``results/cadd_scores/``: the final scores
* ``results/model/`` (at least ``full.*`` and ``best_parameters.json``) and ``results/dataset/imputation_dict.txt``:
  needed to reproduce or extend the scoring
* ``results/visualisation/stats_report.html`` and the configuration files you used

Can be deleted once the final scores exist
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These are not removed automatically. If you need them again (for example after changing a script), Snakemake
recomputes them.

* the alignment intermediates ``results/alignment/{cleaned_maf,marked_ancestor,dedup,row_ordered,merged,stranded}/``
  (very large)
* ``results/whole_genome_variants/``, ``results/whole_genome_annotations/`` and ``results/dataset/whole_genome_snps/``
* ``results/dataset/{derived,simulated}/chr*.npz*`` and ``results/dataset/fold_*`` (can be rebuilt from the
  annotated tables)

Keep ``results/alignment/sorted/`` if you may rerun the conservation analysis or the ancestor extraction.
Per-chunk temporary files (GERP rates, ``.wig`` files, per-block VEP output) are removed automatically.

Cleanup example
~~~~~~~~~~~~~~~

.. code-block:: bash

   # only after results/cadd_scores/ is complete and checked
   rm -rf results/alignment/{cleaned_maf,marked_ancestor,dedup,row_ordered,merged,stranded}
   rm -rf results/whole_genome_variants results/whole_genome_annotations results/dataset/whole_genome_snps

Citing Outputs
--------------

When publishing results using omniCADD scores:

**Method description**:

   "Variant deleteriousness was assessed using omniCADD scores [cite this repository], a machine-learning
   framework based on the CADD methodology (Kircher et al. 2014) adapted for [species]. Scores were computed
   from functional annotations by Ensembl VEP (McLaren et al. 2016) and conservation metrics from PHAST and
   GERP."

**Data availability**:

   "Genome-wide CADD scores for [species] are available at [DOI/URL]."

See Also
--------

* :doc:`workflow` - how the outputs are generated
* :doc:`configuration` - settings that determine them
