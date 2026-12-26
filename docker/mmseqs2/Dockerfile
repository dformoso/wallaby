# Standalone MMseqs2 sidecar container for offline classification of KB-MB assembled contigs.
# Kept separate from dformoso/wallaby-engine:2026.12 so the live 5,000-genome run image is untouched.
FROM debian:bookworm-slim

ARG MMSEQS_VERSION=15-6f452
RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates curl gawk bash && \
    curl -fsSL "https://github.com/soedinglab/MMseqs2/releases/download/${MMSEQS_VERSION}/mmseqs-linux-avx2.tar.gz" \
      | tar -xz -C /opt && \
    ln -s /opt/mmseqs/bin/mmseqs /usr/local/bin/mmseqs && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /data
ENTRYPOINT ["mmseqs"]
