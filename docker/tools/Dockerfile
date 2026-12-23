# Command-line tools for every workflow step except the insertion table.
# Versions are listed in environment.yml and locked in environment.lock.
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

USER root
WORKDIR /tmp

COPY environment.lock .
RUN micromamba create -y -p /opt/env -f environment.lock \
    && micromamba clean -afy \
    && rm environment.lock \
    && ln -s prinseq-lite.pl /opt/env/bin/prinseq \
    && mkdir -p /usr/picard \
    && ln -s /opt/env/share/picard-slim-*/picard.jar /usr/picard/picard.jar

COPY user-settings.mkfg /root/.ncbi/

# Java sizes its heap from the memory limit each job runs under
ENV PATH=/opt/env/bin:$PATH \
    JAVA_TOOL_OPTIONS=-XX:MaxRAMPercentage=75

ENTRYPOINT []
CMD ["/bin/bash"]
