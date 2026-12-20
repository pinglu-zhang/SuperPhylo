# SuperPhylo Docker image (Linux x86_64)
#
# Build:
#   docker build -t superphylo:latest .
#
# Run downstream analysis / consensus directly:
#   docker run --rm -v "$PWD:/data" superphylo:latest superphylo analyze --tree /data/t.nwk --replicates /data/reps/*.nwk -o /data/out
#
# For full `superphylo run` from FASTA, mount external `supermuscle` & `superFastTree`
# binaries into /usr/local/bin or set SUPERPHYLO_SUPERMUSCLE / SUPERPHYLO_SUPERFASTTREE.

FROM ubuntu:22.04 AS builder

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        python3 \
        python3-pip \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . .

RUN make PORTABLE=1 && make install PREFIX=/usr/local

FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive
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
RUN pip3 install --no-cache-dir .

WORKDIR /data
CMD ["superphylo", "check"]
