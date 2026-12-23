#!/bin/bash
# Resolves docker/<image>/environment.yml and writes the exact packages, with
# checksums, to environment.lock. Usage: docker/lock.sh tools|overlaps
set -euo pipefail
cd "$(dirname "$0")/$1"

export MSYS_NO_PATHCONV=1   # stops Git Bash on Windows rewriting container paths
image=$(sed -n 's/^FROM //p' Dockerfile)

docker run --rm -i -u root --entrypoint /bin/bash "$image" -c '
    cat > /tmp/environment.yml
    micromamba create -y -q -p /opt/env -f /tmp/environment.yml >&2
    micromamba env export -p /opt/env --explicit
' < environment.yml > environment.lock.new
grep -q '^https://' environment.lock.new
mv environment.lock.new environment.lock
echo "Locked $(grep -c '^https://' environment.lock) packages in docker/$1/environment.lock"
