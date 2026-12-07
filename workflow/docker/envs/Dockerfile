# One image per frozen conda environment of omniCADD (hydra-genetics style: one container per software set).
# Built from the exact package lists exported from the working Arrhenius envs (docker/locks/<env>.conda.txt is
# a conda "explicit" list with URL + md5 for every package, so the result is identical to the env used so far).
#
# Build context must be workflow/docker (so that locks/ is visible), for example:
#   docker buildx build --platform linux/amd64 --build-arg ENV_NAME=score -f envs/Dockerfile -t omnicadd-score:2026.12 .
# Env names: alignment ancestor annotation common model r_stats score simulation
FROM mambaorg/micromamba:2.0.5

ARG ENV_NAME
USER root

LABEL maintainer="Julia Höglund"
LABEL description="omniCADD frozen environment: ${ENV_NAME}"

COPY locks/${ENV_NAME}.conda.txt /tmp/lock/conda.txt
COPY locks/${ENV_NAME}.pip.txt   /tmp/lock/pip.txt

# 1. conda packages, exactly as listed (explicit URLs, no solving)
RUN micromamba create -y -p /opt/env --file /tmp/lock/conda.txt \
 && micromamba clean --all --yes

# 2. packages that were installed with pip. Lines of the form "name @ file:///..." are conda packages that pip
#    merely reports, so only the "name==version" lines are installed (--no-deps: the lock is already complete).
RUN grep -E '^[A-Za-z0-9_.-]+==' /tmp/lock/pip.txt > /tmp/lock/pip.req || true; \
    if [ -s /tmp/lock/pip.req ]; then \
        /opt/env/bin/python -m pip install --no-deps --no-cache-dir -r /tmp/lock/pip.req; \
    fi \
 && find /opt/env -name '__pycache__' -type d -prune -exec rm -rf {} + 

ENV PATH=/opt/env/bin:$PATH \
    CONDA_PREFIX=/opt/env \
    PYTHONDONTWRITEBYTECODE=1 \
    LC_ALL=C.UTF-8

# Keep a copy of the locks inside the image for provenance
RUN mkdir -p /opt/omnicadd && cp /tmp/lock/* /opt/omnicadd/ && rm -rf /tmp/lock
