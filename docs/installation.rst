Installation
============

This guide covers installing and setting up omniCADD.

Prerequisites
-------------

System Requirements
~~~~~~~~~~~~~~~~~~~

* **Operating System**: Linux or macOS (Windows via WSL2)
* **RAM**: 16+ GB (64+ GB recommended for whole genomes)
* **Storage**: 500+ GB free space
* **CPU**: Multi-core processor (8+ cores recommended)

Software Requirements
~~~~~~~~~~~~~~~~~~~~~

Required Software
^^^^^^^^^^^^^^^^^

* **Snakemake** ≥ 8.0 (≥ 9.0 recommended; required for HPC/SLURM execution via ``snakemake-executor-plugin-slurm``)
* **Conda** or **Mamba** (mamba recommended for faster installation)
* **Git** for cloning the repository

Optional Software
^^^^^^^^^^^^^^^^^

* **Docker** or **Singularity/Apptainer** (for containerized execution)
* **SLURM** job scheduler (for HPC cluster execution, see :doc:`HPC_SETUP`)

Installation Steps
------------------

1. Clone the Repository
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   git clone https://github.com/juliahoglund/omniCADD.git
   cd omniCADD

2. Install Conda/Mamba
~~~~~~~~~~~~~~~~~~~~~~

If you don't have conda installed:

**Miniconda** (recommended):

.. code-block:: bash

   # Linux
   wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
   bash Miniconda3-latest-Linux-x86_64.sh
   
   # macOS
   wget https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh
   bash Miniconda3-latest-MacOSX-x86_64.sh

**Install Mamba** (optional but recommended):

.. code-block:: bash

   conda install -n base -c conda-forge mamba

3. Configure Conda Channels
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Set up bioconda and conda-forge channels:

.. code-block:: bash

   conda config --add channels defaults
   conda config --add channels bioconda
   conda config --add channels conda-forge
   conda config --set channel_priority strict

4. Install Snakemake
~~~~~~~~~~~~~~~~~~~~

Create a dedicated environment for Snakemake:

.. code-block:: bash

   # With mamba (faster)
   mamba create -n snakemake -c conda-forge -c bioconda snakemake
   
   # Or with conda
   conda create -n snakemake -c conda-forge -c bioconda snakemake
   
   # Activate environment
   conda activate snakemake

5. Verify Installation
~~~~~~~~~~~~~~~~~~~~~~~

Check that Snakemake is installed correctly:

.. code-block:: bash

   snakemake --version
   # Should output 8.0.0 or higher (the workflow requires it);
   # use Snakemake 9.x together with the SLURM executor plugin on clusters

Test the workflow:

.. code-block:: bash

   # Dry run to check configuration
   snakemake -n

Optional: Container Setup
--------------------------

Docker Installation
~~~~~~~~~~~~~~~~~~~

**Linux**:

.. code-block:: bash

   # Install Docker Engine
   curl -fsSL https://get.docker.com -o get-docker.sh
   sudo sh get-docker.sh
   
   # Add user to docker group
   sudo usermod -aG docker $USER
   # Log out and back in for this to take effect

**macOS**:

Download and install Docker Desktop from https://www.docker.com/products/docker-desktop

Singularity/Apptainer (HPC Clusters)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Most HPC systems have Singularity/Apptainer pre-installed. Check with:

.. code-block:: bash

   singularity --version
   # or
   apptainer --version

If not available, contact your system administrator.

The images used by the pipeline (GERP, PHAST, VEP, mafTools, SnpEff, Augustus) are listed in the
``containers:`` block of your run configuration and are pulled automatically on first use. Keep all
six entries in your config: a rule whose entry is missing runs without a container and fails
because the tool is not installed. See :doc:`SETUP` for details.

Environment Setup
-----------------

The pipeline uses multiple conda environments for different steps. These are automatically 
created by Snakemake when you run the workflow with ``--use-conda``.

**Important**: The first run will take longer (30-90 minutes) as conda environments are created.

Pre-create Environments (Optional)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To pre-create all environments before running the pipeline:

.. code-block:: bash

   # Create all environments
   snakemake --use-conda --conda-create-envs-only --cores 1

Verify Environment Creation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Check that environments were created:

.. code-block:: bash

   ls .snakemake/conda/
   # Should show multiple environment directories

Next Steps
----------

After successful installation:

1. ✅ Read :doc:`input_data` to prepare your genomic resources
2. ✅ Configure the pipeline in :doc:`configuration`
3. ✅ Run the workflow following the user guide
4. ✅ On a SLURM cluster, follow :doc:`HPC_SETUP`

Additional Resources
--------------------

* **Snakemake Documentation**: https://snakemake.readthedocs.io/
* **Conda User Guide**: https://docs.conda.io/projects/conda/en/latest/user-guide/
* **Bioconda**: https://bioconda.github.io/
