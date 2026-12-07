#!/bin/bash
# A/B test of the score_variants rule on one EXISTING chunk: conda env vs container, same inputs, outputs compared.
# Run from the pipeline directory on Arrhenius (e.g. shared/omniCADD/restructure) with no job writing to that chunk.
#   bash workflow/docker/envs/test_score_variants.sh <omnicadd-score.sif> <chr> <part> <cols>
# e.g. bash workflow/docker/envs/test_score_variants.sh ../../omnicadd-score.sif 18 5 <cols-dir-name under results/model>
# The scoring script only reads the chunk's npz triplet and the model pickles, all of which are kept after a run.
set -euo pipefail
sif="$1"; chr="$2"; part="$3"; cols="$4"
shared="${SHARED_ROOT:-/nobackup/proj/disk/naiss2026-4-1837}"
env_prefix="${SCORE_ENV:-$shared/shared/conda-envs/ec27f48915dbcea9712040b8b1a76845_}"

data="results/dataset/whole_genome_snps/chr${chr}/${part}.npz"
model="results/model/${cols}/full.mod.pickle"
scaler="results/model/${cols}/full.scaler.pickle"
script="workflow/scripts/score_variants/model_predict.py"
for f in "$data" "$model" "$scaler" "$script"; do [ -e "$f" ] || { echo "missing $f" >&2; exit 1; }; done

out="$(mktemp -d "${TMPDIR:-/tmp}/score_ab.XXXXXX")"
args=(-i "$data" --model "$model" --scaler "$scaler" --sort --no-header)

echo "== conda env"
PYTHONDONTWRITEBYTECODE=1 "$env_prefix/bin/python3" "$script" "${args[@]}" -o "$out/conda.csv" 2> "$out/conda.err"
echo "== container"
apptainer exec -B "$shared" "$sif" python3 "$script" "${args[@]}" -o "$out/container.csv" 2> "$out/container.err"

wc -l "$out/conda.csv" "$out/container.csv"
if cmp -s "$out/conda.csv" "$out/container.csv"; then
    echo "IDENTICAL (byte for byte)"; rm -rf "$out"
else
    echo "DIFFERENT, comparing numerically:"
    python3 - "$out/conda.csv" "$out/container.csv" <<'PY'
import sys, csv
a = list(csv.reader(open(sys.argv[1]))); b = list(csv.reader(open(sys.argv[2])))
print("rows", len(a), len(b))
n = min(len(a), len(b)); bad = 0; maxd = 0.0
for x, y in zip(a, b):
    if x[:4] != y[:4]: bad += 1
    else: maxd = max(maxd, abs(float(x[4]) - float(y[4])))
print("rows with different chr/pos/ref/alt:", bad, " max abs score difference:", maxd)
PY
    echo "outputs kept in $out"
fi
