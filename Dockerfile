# AF_cache 2.0 image for the AF2 steps of the pipeline.
# The Python/conda stack is environments/af2.yaml (the same file `-profile conda` uses).
# CUDA libraries come with the jax[cuda12] wheels, so the base image needs no CUDA;
# the host needs an NVIDIA driver (CUDA 12 compatible).
#
# Build:  docker build -t af_cache:2.0 .
# Builds for linux/amd64 and linux/arm64 (e.g. Grace-Hopper).
#
# Parts derived from the AlphaFold Dockerfile, Copyright 2021 DeepMind Technologies
# Limited, Apache License 2.0.

FROM ubuntu:24.04

ARG MMSEQS_VERSION=20-ae60e
ARG DEBIAN_FRONTEND=noninteractive
SHELL ["/bin/bash", "-o", "pipefail", "-c"]

RUN apt-get update --quiet \
    && apt-get install --no-install-recommends --yes --quiet ca-certificates wget bzip2 tzdata \
    && rm -rf /var/lib/apt/lists/*

# Conda (Miniforge, conda-forge only) and the AF2 environment.
ENV CONDA_DIR=/opt/conda
RUN wget -q -O /tmp/miniforge.sh \
        "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-$(uname -m).sh" \
    && bash /tmp/miniforge.sh -b -p ${CONDA_DIR} \
    && rm /tmp/miniforge.sh
COPY environments/af2.yaml /tmp/af2.yaml
RUN ${CONDA_DIR}/bin/conda env update --quiet --name base --file /tmp/af2.yaml \
    && ${CONDA_DIR}/bin/conda clean --all --force-pkgs-dirs --yes \
    && ${CONDA_DIR}/bin/pip cache purge || true
ENV PATH="${CONDA_DIR}/bin:${PATH}"

# GPU build of MMseqs2 (static binary). Put first on PATH, ahead of the CPU build from conda.
RUN arch=$([ "$(uname -m)" = aarch64 ] && echo "-arm64" || echo "") \
    && wget -q "https://github.com/soedinglab/MMseqs2/releases/download/${MMSEQS_VERSION}/mmseqs-linux-gpu${arch}.tar.gz" \
    && tar xzf mmseqs-linux-gpu*.tar.gz -C /opt \
    && rm mmseqs-linux-gpu*.tar.gz
ENV PATH="/opt/mmseqs/bin:${PATH}"

# Pipeline code. Nextflow also puts the run's own bin/ and project dir first on
# PATH/PYTHONPATH; this copy makes the image usable on its own.
COPY . /app/af_cache
RUN wget -q -P /app/af_cache/alphafold/common/ \
        https://git.scicore.unibas.ch/schwede/openstructure/-/raw/7102c63615b64735c4941278d92b554ec94415f8/modules/mol/alg/src/stereo_chemical_props.txt
ENV AF_CACHE="/app/af_cache" \
    PYTHONPATH="/app/af_cache" \
    PATH="/app/af_cache/bin:${PATH}"

CMD ["/bin/bash"]
