# Running omniCADD on a SLURM cluster

omniCADD is developed and tested on SLURM clusters. This page is site-independent: it explains
how the pipeline is meant to be run on an HPC system, which settings matter, and how to diagnose
the failures you are most likely to meet.

## How a cluster run works

- One **orchestrator** Snakemake process builds the job graph and submits work to SLURM.
- Every rule (or every *group* of rules, see below) runs as its **own SLURM job**. Nothing heavy
  runs inside the orchestrator.
- Run the orchestrator **as a batch job**, not in a login-node session. It survives disconnects,
  and any step that Snakemake decides to run "locally" still gets compute-node resources.
- Snakemake tracks progress on disk. If the orchestrator stops, for any reason, submit it again and it
  resumes where it left off.

## 1. Prerequisites

- A SLURM account and partition you may submit to.
- Project storage with enough quota for results, conda environments and the container image cache
  (a home directory is usually too small).
- Apptainer or Singularity (often a module). Up to six tools run in containers: GERP, PHAST, VEP,
  mafTools, SnpEff and Augustus (which ones you need depends on your configuration).
- Python 3 for the orchestrator environment.

## 2. Install the orchestrator

Create a small virtual environment for Snakemake and the SLURM executor plugin. Do not put the
pipeline's own tools in it; those come from the per-rule conda environments and containers.

```bash
cd /path/to/omniCADD
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install "snakemake>=9" "snakemake-executor-plugin-slurm==0.11.2" pandas
```

The pipeline was tested with Snakemake 9.27.0 and executor plugin 0.11.2. Newer plugin versions
gave problems in our runs, so the plugin version is pinned. The `.venv` directory is
git-ignored.

## 3. Create your profile

A Snakemake *profile* holds the SLURM settings. Start from the template:

```bash
cp -r config/slurm/template config/slurm/mycluster
mkdir -p slurm            # SLURM stdout/stderr for the rule jobs are written here
```

Edit `config/slurm/mycluster/config.yaml` and change every value marked `CHANGE ME`:

| Setting | Meaning |
|---|---|
| `slurm_account` | Your SLURM account / project allocation |
| `slurm_partition` | Partition the rule jobs are submitted to |
| `conda-prefix` | Where the per-rule conda environments are created (project storage) |
| `apptainer-prefix` | Where container images are cached (project storage) |
| `singularity-args` | `-B` bind mounts: every directory containers must read or write |

Settings in the template that you normally leave alone, and why:

| Setting | Why |
|---|---|
| `local-cores: 0` | Every job, including jobs discovered after a checkpoint, is submitted to SLURM instead of running inside the orchestrator |
| `jobs: 50` | Maximum jobs in flight; lower it on a busy cluster |
| `latency-wait: 300` | Shared filesystems can take minutes to show a freshly written file; too low gives `MissingOutputException` even though the job succeeded |
| `retries: 2`, `restart-times: 2` | Failed jobs are retried, and many rules ask for more memory and time on each retry (see section 4) |
| `rerun-triggers: input` | A rule reruns only when one of its declared **input files** changed (see "What triggers reruns") |
| `keep-going`, `rerun-incomplete` | Other branches continue after a failure; interrupted jobs are rerun |
| `groups` / `group-components` | Many small rules are bundled into one SLURM job per group (for example `maf_part_group`) to avoid thousands of tiny jobs. The component count is sized so that a bundle fits its time and memory request |

### What triggers reruns

With `rerun-triggers: input`, Snakemake reruns a rule only if a file listed under its `input:` is
newer than its outputs. Scripts are declared as inputs, so **editing a script reruns that rule and
everything downstream of it**. Editing a rule's shell command, its resources, or a config file does
**not** by itself rerun anything. On a shared project directory, avoid anything that touches script
timestamps without changing them (such as `git stash` and `git stash pop`, or switching branches)
once expensive results exist; run `snakemake -n` first and check the job table.

## 4. Resources

Resource requests live in `config/resources.yaml` (template: `config/resources.default.yaml`),
keyed by rule name and read by `get_resource()` in the rules.

- Rules that need more on a retry scale `mem_mb` and runtime by the attempt number.
  A few cap the factor at 2.
- **A rule listed under `set-resources` in the profile overrides the rule's own `mem_mb`, and
  that silently switches off its retry scaling.** Only list a rule there if you want a fixed value.
- Keep the base request of rules that scale by attempt below the node memory limit divided by the
  cap, or the retry will never be schedulable.
- Memory-hungry steps are the largest chromosomes: sorting alignments, GERP/PHAST on large chunks,
  merging annotations, and the whole-training-set steps of the model stage. Measure instead of
  guessing:

```bash
sacct -j <jobid> --format=JobID,State,Elapsed,MaxRSS,ReqMem,NodeList
```

Use the `MaxRSS` of the step line (the one named `<jobid>.0`) and give the rule about 1.5x that.

## 5. Point the pipeline at your data

Start from `config/config.default.yaml`, copy it to your own run config and pass it with
`--configfile`. See {doc}`configuration` and {doc}`input_data`. Two things matter specifically on
a cluster:

- The `containers:` block must list **all** images (`augustus`, `snpeff`, `maftools`, `gerp`,
  `phast`, `vep`). A missing entry does not raise an error: the rule simply runs without a
  container and fails because the tool is not installed on the node.
- Paths in the run config are relative to the pipeline directory unless you give absolute paths.

## 6. Run

Dry run first, with the orchestrator environment active:

```bash
source .venv/bin/activate
snakemake --profile config/slurm/mycluster --configfile config/my_run.yaml -n -- <target files>
```

Check the **Job stats** table. If jobs appear that you did not expect to rerun (for example
alignment or GERP jobs after you only changed a model script), stop and find out which input
changed.

Then run the orchestrator as a batch job. A minimal example (`submit.sbatch`):

```bash
#!/bin/bash
#SBATCH --job-name=omnicadd_orchestrator
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=slurm/orchestrator_%j.out
#SBATCH --error=slurm/orchestrator_%j.err

module load apptainer          # whatever your site calls it
cd /path/to/omniCADD
source .venv/bin/activate

# Never start a second orchestrator on top of a running one, and never on top of
# orphaned rule jobs left by an orchestrator that died: two Snakemake processes
# working in the same directory delete and overwrite each other's outputs.
# Snakemake tags every job it submits with a comment starting "rule_".
other=$(squeue -u "$USER" -h -n omnicadd_orchestrator -o '%A' | grep -v "^${SLURM_JOB_ID}$" || true)
orphans=$(squeue -u "$USER" -h -o '%A %k' | awk '$2 ~ /^rule_/ {print $1}' || true)
if [ -n "$other" ] || [ -n "$orphans" ]; then
    echo "Jobs from a previous run are still active: $other $orphans" >&2
    exit 1
fi
rm -rf .snakemake/locks/

snakemake --profile config/slurm/mycluster --configfile config/my_run.yaml \
    -- results/model/All/full.mod.pickle
```

Submit it with `sbatch submit.sbatch`. If the orchestrator job hits its time limit or is killed,
check `squeue -u $USER` and wait for (or `scancel`) any leftover rule jobs, then submit it again.

A useful optional addition: SLURM sometimes rejects submissions with `Slurm job queue full` /
`MaxJobCount limit reached` when the whole cluster is busy. That error kills the orchestrator even
though the jobs it already submitted keep running. If you see it often, make the batch script
grep its own `.err` file for that message after Snakemake exits and `sbatch` itself again (with a
retry cap), instead of treating it as a real failure.

### Targets

Build the pipeline in stages so that you can check results and resource usage as you go:
ancestor sequences, derived and simulated variants, annotations, the `.npz` model inputs
(`results/dataset/{derived,simulated}/chr*.npz`), cross-validation
(`results/model/All/model_evaluation_summary.tsv`), the final model
(`results/model/All/full.mod.pickle`) and finally the scores in `results/cadd_scores/`.
{doc}`workflow` describes each module and its outputs.

## 7. Monitoring and logs

```bash
squeue -u $USER
sacct -j <jobid> --format=JobID,State,ExitCode,MaxRSS,ReqMem,Elapsed,NodeList
```

Where to look when a rule fails:

1. **The rule's own log**, `results/logs/<rule>/...`. Contains the script's stderr, but only for the
   command the rule redirects. An **empty log** usually means the job died before the script
   started or was killed by the scheduler.
2. **The SLURM job output**, `slurm/slurm_<name>_<jobid>.out` / `.err`. Contains everything else:
   container start-up errors, shell errors before the script, out-of-memory messages. Single-rule
   jobs are named after the rule. **Grouped jobs get an opaque UUID as name**, so search by job id:
   `ls slurm/*<jobid>*`.
3. `.snakemake/slurm_logs/...` is Snakemake's own bookkeeping log for the submission; it is often
   nearly empty.

The job id is printed by the orchestrator (`has been submitted with SLURM jobid ...`) and in the
error block of a failed job.

## 8. Troubleshooting

| Symptom | Likely cause and fix |
|---|---|
| `Error ... exit status 137`, `oom_kill event`, `Out Of Memory` | Out of memory. Check `MaxRSS` with `sacct`, raise `mem_mb` in `resources.yaml`. Make sure the rule is not overridden in the profile's `set-resources` (that disables retry scaling) |
| `TIMEOUT` | Raise the rule's `time` / `runtime` in `resources.yaml` |
| `MissingOutputException ... might be due to filesystem latency` | On a busy shared filesystem a finished job's outputs can take minutes to appear: raise `latency-wait`. If it persists for container rules, a **bind mount** probably does not cover the directory the container writes to; add it to `singularity-args` |
| Same exception but one output is never written by the script | The rule declares an output that nothing creates. Fix the rule; waiting longer cannot help |
| `Slurm job queue full` / `MaxJobCount limit reached` | The cluster is busy (check your own limit with `sacctmgr show assoc user=$USER format=account,MaxSubmitJobs,MaxJobs`). Lower `jobs:` and resubmit; running jobs are not lost |
| `Unable to obtain modification time ... concurrent process has deleted it` | Two Snakemake processes in one directory. Make sure only one orchestrator and no orphaned rule jobs exist before resubmitting |
| `No module named snakemake` right after start-up | The orchestrator environment is incomplete; reinstall into `.venv` (section 2) |
| A tool is "not found" inside a rule that should use a container | The `containers:` entry is missing from the run config (section 5) |
| A rule log is empty and the job shows `FAILED` | Read the SLURM job output file (section 7) |

## 9. Checking the ancestral alignment

After the alignment steps have run, confirm that no un-marked ancestral rows remain in the sorted
alignments:

```bash
bash scripts/utilities/check_stray_ancestral_sequences.sh
```

It reports, per chromosome, whether `results/alignment/sorted/chr*.maf.lz4` still contains an
`s ancestral_sequences.*` row. There should be none.

