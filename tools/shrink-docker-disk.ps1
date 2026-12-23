# Gives back the space that Docker's disk image holds but does not use.
#
# Docker Desktop keeps its images and volumes in one file, docker_data.vhdx. The file grows when Docker writes and never shrinks by itself,
# so after a run that converted hundreds of gigabytes it can be several times the size of what it holds. This compacts it.
#
# It must run as administrator (diskpart needs that), with Docker Desktop stopped. Before it:
#   1. delete what Docker no longer needs (docker volume rm, docker builder prune, rm -rf of old reads in the scratch volume),
#   2. tell the disk which blocks are free, from a container that has the one capability fstrim needs:
#        docker run --rm --cap-add SYS_ADMIN -v wallaby_scratch:/work --entrypoint fstrim dformoso/wallaby-engine:2026.12 -v /work
#      (the first pass after Docker's engine has been restarted trims all free space; later passes only what changed),
#   3. docker desktop stop, then wsl --shutdown.
# Compacting returns only the blocks that were trimmed, so step 2 matters. Afterwards start Docker Desktop again, as an ordinary user.
#
#   powershell -File tools\shrink-docker-disk.ps1 -Log outputs\.host\shrink.log        (from an administrator PowerShell)
#requires -RunAsAdministrator
param(
    [string]$Vhdx = (Join-Path $env:LOCALAPPDATA 'Docker\wsl\disk\docker_data.vhdx'),
    [string]$Log = (Join-Path $env:TEMP 'shrink-docker-disk.log')
)
$ErrorActionPreference = 'Stop'
$script = Join-Path $env:TEMP 'wallaby-compact.txt'

function Write-Log($text) { ('{0}  {1}' -f (Get-Date -Format 's'), $text) | Add-Content -Path $Log -Encoding ascii }

try {
    Write-Log "start; image $Vhdx"
    $before = (Get-Item $Vhdx).Length
    Write-Log ('size before: {0:N1} GB' -f ($before / 1GB))
    # the image must not be in use: opening it exclusively fails while Docker Desktop or WSL still hold it
    try { $handle = [IO.File]::Open($Vhdx, 'Open', 'ReadWrite', 'None'); $handle.Close() }
    catch { throw "the image is still in use (run docker desktop stop and wsl --shutdown first): $($_.Exception.Message)" }
    @("select vdisk file=`"$Vhdx`"", 'attach vdisk readonly', 'compact vdisk', 'detach vdisk', 'exit') | Set-Content $script -Encoding ascii
    $out = (& diskpart /s $script 2>&1 | Out-String).Trim()
    Write-Log $out
    $after = (Get-Item $Vhdx).Length
    Write-Log ('size after: {0:N1} GB; given back {1:N1} GB' -f ($after / 1GB), (($before - $after) / 1GB))
    Write-Log 'finished'
}
catch {
    Write-Log "FAILED: $($_.Exception.Message)"
    try {  # never leave the image attached to Windows
        @("select vdisk file=`"$Vhdx`"", 'detach vdisk', 'exit') | Set-Content $script -Encoding ascii
        & diskpart /s $script | Out-Null
    } catch { }
    exit 1
}
