# The engine's tools and Python. The engine itself is the wallaby/ folder of this
# repository, which compose.yaml mounts at /wallaby/wallaby.
# Versions are listed in environment.yml and locked in environment.lock.
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

USER root
WORKDIR /tmp

COPY environment.lock .
RUN micromamba create -y -p /opt/env -f environment.lock \
    && micromamba clean -afy \
    && rm environment.lock

ENV PATH=/opt/env/bin:$PATH \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

WORKDIR /wallaby
ENTRYPOINT ["python", "-m", "wallaby"]
