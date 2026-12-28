# Unified all-in-one SuperPhylo Docker image (Linux x86_64: CPU by default, --gpu enables CUDA 12)
# Bundles: supermuscle + superfasttree + supermre + superphylo-diag + superphylo + zstd
#
# Build unified all-in-one CPU + CUDA image (default):
#   docker build -t superphylo:latest .
#
# Build core-only image (supermre + superphylo-diag + superphylo, no external alignment/tree engines):
#   docker build --target core -t superphylo:core .
#
# Example runs (same image works on both CPU-only and NVIDIA GPU hosts):
#   docker run --rm -v "$PWD:/data" superphylo:latest superphylo run -i /data/seqs.fa -o /data/out
#   docker run --rm --gpus all -v "$PWD:/data" superphylo:latest superphylo run -i /data/seqs.fa -o /data/out --gpu
#   docker run --rm -v "$PWD:/data" superphylo:latest superphylo analyze /data/out --tax /data/taxonomy.tsv -o /data/out_tax

ARG BASE_IMAGE=ubuntu:22.04
ARG RUNTIME_IMAGE=ubuntu:22.04
ARG SUPERMUSCLE_IMAGE=pingluzhang/supermuscle:1.0.0
ARG SUPERFASTTREE_IMAGE=pingluzhang/superfasttree:1.0.0

FROM ${BASE_IMAGE} AS builder

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . .
RUN ARCH=$(uname -m) && \
    if [ "$ARCH" = "x86_64" ]; then EXTRA_ARCH="-march=x86-64"; else EXTRA_ARCH=""; fi && \
    make -j"$(nproc)" ARCH_FLAGS="$EXTRA_ARCH" && \
    make install PREFIX=/usr/local

FROM ${RUNTIME_IMAGE} AS core

ENV DEBIAN_FRONTEND=noninteractive \
    NVIDIA_VISIBLE_DEVICES=all \
    NVIDIA_DRIVER_CAPABILITIES=compute,utility
RUN apt-get update && apt-get install -y --no-install-recommends \
        python3 \
        python3-pip \
        libgomp1 \
        libstdc++6 \
        zstd \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /usr/local/bin/supermre /usr/local/bin/supermre
COPY --from=builder /usr/local/bin/superphylo-diag /usr/local/bin/superphylo-diag

WORKDIR /opt/superphylo
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN pip3 install --no-cache-dir --upgrade "setuptools>=61.0" wheel \
    && pip3 install --no-cache-dir --no-build-isolation --no-deps .

WORKDIR /data
ENTRYPOINT []
CMD ["superphylo", "check"]

FROM ${SUPERMUSCLE_IMAGE} AS sm
FROM ${SUPERFASTTREE_IMAGE} AS sft

FROM core AS all-in-one
COPY --from=sm /usr/local/bin/supermuscle /usr/local/bin/supermuscle
COPY --from=sft /usr/local/bin/superfasttree /usr/local/bin/superfasttree

WORKDIR /data
ENTRYPOINT []
CMD ["superphylo", "check"]
