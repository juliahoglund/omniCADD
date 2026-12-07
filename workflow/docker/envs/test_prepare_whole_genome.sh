#!/bin/bash
# A/B test of prepare_whole_genome on one chunk: conda env vs container, same input, outputs compared with each
# other AND with the npz triplet the real run produced. Nothing in results/ is overwritten: test outputs go to a
# scratch directory.
#
# Step 1 (once per chunk): regenerate the temp input. The chunk's *_annotated.tsv was deleted after the real run
# (it is temp()). Ask Snakemake for exactly that file and keep it with --notemp. This does NOT touch the npz:
#
#   cd /nobackup/proj/disk/naiss2026-4-1837/shared
#   sbatch --export=NONE,SNAKEMAKE_FLAGS=--notemp,TARGET=results/whole_genome_annotations/chr18/<part>_annotated.tsv \
#          omniCADD_config/arrhenius/submit_full_run.sbatch
# (the sbatch sets DRYRUN=0 itself; only do this while no other orchestrator is running, it refuses to start otherwise)
#
# Step 2 (from shared/omniCADD/restructure, on a compute node or interactive allocation, not the login node):
#   bash workflow/docker/envs/test_prepare_whole_genome.sh <omnicadd-annotation.sif> <chr> <part>
#
# Step 3: delete the regenerated results/whole_genome_annotations/chr<chr>/<part>_annotated.tsv again, so the
# directory is back to how it was (the script prints the rm command).
set -euo pipefail
sif="$1"; chr="$2"; part="$3"
shared="${SHARED_ROOT:-/nobackup/proj/disk/naiss2026-4-1837}"
env_prefix="${ANNOTATION_ENV:-$shared/shared/conda-envs/4092910c399b8abfb138f4d6bc337054_}"

data="results/whole_genome_annotations/chr${chr}/${part}_annotated.tsv"
ref="results/dataset/whole_genome_snps/chr${chr}/${part}.npz"
imputation="results/dataset/imputation_dict.txt"
processing="${PROCESSING_CONFIG:-config/annot_processing_config.tsv}"
interactions="${INTERACTION_CONFIG:-config/annot_combination_config.tsv}"
script="workflow/scripts/combine_annotations/prepare_annotated_data.py"
for f in "$data" "$ref" "$ref.meta.csv.gz" "$ref.columns.csv" "$imputation" "$processing" "$interactions" "$script"; do
    [ -e "$f" ] || { echo "missing $f (see step 1 in the header of this script)" >&2; exit 1; }
done

out="$(mktemp -d "${TMPDIR:-/tmp}/prep_ab.XXXXXX")"
mkdir -p "$out/conda" "$out/container"
# the script can write to the imputation dictionary, so give each run its own copy and never the real file
cp "$imputation" "$out/conda/imputation_dict.txt"; cp "$imputation" "$out/container/imputation_dict.txt"
args=(-i "$data" --processing-config "$processing" --interaction-config "$interactions")

echo "== conda env"
PYTHONDONTWRITEBYTECODE=1 "$env_prefix/bin/python3" "$script" "${args[@]}" --imputation-dict "$out/conda/imputation_dict.txt" --npz "$out/conda/$part.npz" > "$out/conda.log"
echo "== container"
apptainer exec -B "$shared" "$sif" python3 "$script" "${args[@]}" --imputation-dict "$out/container/imputation_dict.txt" --npz "$out/container/$part.npz" > "$out/container.log"

echo "== compare"
apptainer exec -B "$shared" "$sif" python3 - "$out/conda/$part.npz" "$out/container/$part.npz" "$ref" <<'PY'
import sys, gzip
import numpy as np

def load(p):
    z = np.load(p, allow_pickle=False)
    return {k: z[k] for k in z.files}

def same(a, b, name):
    if a.keys() != b.keys():
        return f"{name}: different arrays {sorted(a)} vs {sorted(b)}"
    worst = 0.0
    for k in a:
        x, y = a[k], b[k]
        if x.shape != y.shape:
            return f"{name}: array {k} shape {x.shape} vs {y.shape}"
        if np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y):
            continue
        if x.dtype.kind == "f":
            worst = max(worst, float(np.nanmax(np.abs(x - y))))
        else:
            return f"{name}: array {k} differs (non-float)"
    return f"{name}: identical" if worst == 0 else f"{name}: max abs difference {worst:g}"

conda, cont, ref = (load(p) for p in sys.argv[1:4])
print(same(conda, cont, "conda vs container   "))
print(same(cont, ref,   "container vs real run"))
print(same(conda, ref,  "conda vs real run    "))
PY

for kind in conda container; do
    if [ "$(zcat "$out/$kind/$part.npz.meta.csv.gz" | md5sum)" = "$(zcat "$ref.meta.csv.gz" | md5sum)" ]; then
        echo "meta.csv.gz $kind vs real run: identical"; else echo "meta.csv.gz $kind vs real run: DIFFERENT"; fi
    if cmp -s "$out/$kind/$part.npz.columns.csv" "$ref.columns.csv"; then
        echo "columns.csv $kind vs real run: identical"; else echo "columns.csv $kind vs real run: DIFFERENT"; fi
    if cmp -s "$out/$kind/imputation_dict.txt" "$imputation"; then
        echo "imputation dict $kind: unchanged"; else echo "imputation dict $kind: CHANGED by the script (compare $out/$kind/imputation_dict.txt)"; fi
done
echo "scratch outputs: $out   (rm -rf it when done)"
echo "afterwards remove the regenerated input:  rm $data"
