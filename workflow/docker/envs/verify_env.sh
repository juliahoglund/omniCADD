#!/bin/bash
# Check that a container holds exactly the packages of the frozen conda env.
# Usage (on the cluster):  bash verify_env.sh <image.sif> <env-name>      e.g.  bash verify_env.sh omnicadd-score.sif score
# Compares: (1) conda package list, (2) pip packages, (3) key tool versions, with the lock files in docker/locks.
set -euo pipefail
sif="$1"; env="$2"
locks="$(cd "$(dirname "$0")/../locks" && pwd)"

echo "== conda packages: lock vs container"
diff <(grep -E '^https' "$locks/$env.conda.txt" | sed 's#.*/##; s/#.*//' | sort) \
     <(apptainer exec "$sif" micromamba list -p /opt/env --explicit 2>/dev/null | grep -E '^https' | sed 's#.*/##; s/#.*//' | sort) \
    && echo "identical"

echo "== pip packages (name==version only): lock vs container"
diff <(grep -E '^[A-Za-z0-9_.-]+==' "$locks/$env.pip.txt" | tr 'A-Z_' 'a-z-' | sort) \
     <(apptainer exec "$sif" python -m pip freeze 2>/dev/null | grep -E '^[A-Za-z0-9_.-]+==' | tr 'A-Z_' 'a-z-' | sort) \
    && echo "identical"

echo "== tool versions"
apptainer exec "$sif" python -c "import sys; print('python', sys.version.split()[0])"
for m in numpy pandas scipy sklearn pysam Bio; do
    apptainer exec "$sif" python -c "import $m; print('$m', $m.__version__)" 2>/dev/null || true
done
