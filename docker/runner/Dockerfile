# Runs the workflows: Cromwell, its validator (womtool), and the Docker client
# that starts each task in its own container.
FROM docker:29.10.2-cli@sha256:cc8dfc3346c62e18fef4a763004e6a4a09edbe23c2796b5a531bc416fea27439 AS docker

FROM eclipse-temurin:17-jre-noble@sha256:f6a19c1962bad247c71c7a265ea3bd4798a09791fd09b5b43ef91cca6c70902e

ADD --checksum=sha256:e0e3a050d4124e81369a79059e5774142b2f06bd89df4a0b035f559db85cedf5 \
    https://github.com/broadinstitute/cromwell/releases/download/92/cromwell-92.jar /opt/cromwell.jar
ADD --checksum=sha256:99cd3675c48696470f4d4e8b397fc613d7b342eb2ef2fa96f86db114bd9ed5f8 \
    https://github.com/broadinstitute/cromwell/releases/download/92/womtool-92.jar /opt/womtool.jar
COPY --from=docker /usr/local/bin/docker /usr/local/bin/docker
COPY --chmod=755 wallaby run-task /usr/local/bin/

# The workflows and their inputs use paths relative to this folder
WORKDIR /wallaby/workflows/scripts
ENTRYPOINT ["wallaby"]
