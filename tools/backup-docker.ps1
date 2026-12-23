# Saves the engine image and the volume wallaby_scratch (genome indexes, the human reference, the stamps of finished scans) to the Windows disk,
# so that a docker volume prune, a reset of Docker Desktop or a lost virtual disk does not cost hours of work.
# The volume is read-only here and the files are written to an NTFS folder, so Docker's own disk image does not grow.
#
#   .\tools\backup-docker.ps1                 # to outputs\docker-backup
#   .\tools\backup-docker.ps1 -To D:\backup
#
# Restore (Docker running):
#   docker load -i <folder>\wallaby-engine-2026.12.tar
#   docker volume create wallaby_scratch
#   docker run --rm -v wallaby_scratch:/data -v <folder with forward slashes>:/backup --entrypoint tar dformoso/wallaby-engine:2026.12 -xf /backup/wallaby_scratch.tar -C /data
param([string]$To = (Join-Path $PSScriptRoot '..\outputs\docker-backup'))
$ErrorActionPreference = 'Stop'
New-Item -ItemType Directory -Force $To | Out-Null
$To = (Resolve-Path $To).Path
$log = Join-Path $To 'backup.log'
function Say($text) { ('{0:yyyy-MM-dd HH:mm:ss}  {1}' -f (Get-Date), $text) | Tee-Object -FilePath $log -Append }
function Check($what) { if ($LASTEXITCODE -ne 0) { Say "FAILED: $what (exit code $LASTEXITCODE)"; throw $what } }

$image = 'dformoso/wallaby-engine:2026.12'
Say "image id: $((docker image inspect $image --format '{{.Id}}') -join '')"; Check 'docker image inspect'
$tar = Join-Path $To 'wallaby-engine-2026.12.tar'
docker save $image -o $tar; Check 'docker save'
Say ('image saved: {0:N0} bytes' -f (Get-Item $tar).Length)

$expected = ((docker run --rm -v wallaby_scratch:/data:ro --entrypoint du $image -sb /data) -split '\s+')[0]; Check 'du of the volume'
Say "volume wallaby_scratch holds $expected bytes"
$forward = $To.Replace('\', '/')
docker run --rm --memory 4g -v wallaby_scratch:/data:ro -v "${forward}:/backup" --entrypoint tar $image -cf /backup/wallaby_scratch.tar -C /data .; Check 'tar of the volume'
$size = (Get-Item (Join-Path $To 'wallaby_scratch.tar')).Length
Say ('volume saved: {0:N0} bytes (the volume held {1:N0})' -f $size, [int64]$expected)
if ($size -lt [int64]$expected) { Say 'WARNING: the archive is smaller than the data it should hold'; exit 1 }
Say 'done'
