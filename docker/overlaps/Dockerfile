# R and Python scripts that build the insertion table.
# Versions are listed in environment.yml and locked in environment.lock.
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

USER root
WORKDIR /tmp

COPY environment.lock .
RUN micromamba create -y -p /opt/env -f environment.lock \
    && micromamba clean -afy \
    && rm environment.lock

COPY analyze_srr.r filter_srr.py ./

ENV PATH=/opt/env/bin:$PATH

ENTRYPOINT []
CMD ["/bin/bash"]
