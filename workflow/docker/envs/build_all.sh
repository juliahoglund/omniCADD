#!/bin/bash
# Build (and optionally push) one image per frozen env. Run from workflow/docker:  bash envs/build_all.sh [push]
# The cluster is linux/amd64; on an Apple-silicon Mac the platform flag makes docker emulate it (slower, fine).
set -euo pipefail
cd "$(dirname "$0")/.."
tag="${TAG:-2026.12}"
user="${DOCKERHUB_USER:-juliahoglund}"
out="--load"; [ "${1:-}" = "push" ] && out="--push"
for env in alignment ancestor annotation common model r_stats score simulation; do
    img="${user}/omnicadd-${env//_/-}:${tag}"
    docker buildx build --platform linux/amd64 --build-arg ENV_NAME="$env" -f envs/Dockerfile -t "$img" \
        $out .
done
