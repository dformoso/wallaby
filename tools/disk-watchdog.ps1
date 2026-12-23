# Keeps an eye on the free space of a drive while a run is on.
#
# Every few seconds it adds a row to outputs\.host\disk.csv: the free space, the size of Docker's disk image and of the reads waiting on
# disk. If the drive falls under -StopBelowGB it stops the containers of this project (the engine and the SRA downloads), so that Windows
# and the programs of other sessions never run out of disk, and leaves outputs\.host\STOPPED-BY-WATCHDOG.txt to say so. A run that was
# stopped carries on where it stopped when it is started again. It touches nothing else.
#
#   powershell -File tools\disk-watchdog.ps1 -StopBelowGB 100
param(
    [string]$Drive = 'C',
    [double]$StopBelowGB = 100,
    [double]$WarnBelowGB = 150,
    [int]$Seconds = 15,
    [string[]]$ContainerNames = @('wallaby-predl')
)
$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
$folder = Join-Path $root 'outputs\.host'
New-Item -ItemType Directory -Force $folder | Out-Null
$csv = Join-Path $folder 'disk.csv'
$note = Join-Path $folder 'STOPPED-BY-WATCHDOG.txt'
$reads = Join-Path $root 'outputs\.reads'
$vhdx = Join-Path $env:LOCALAPPDATA 'Docker\wsl\disk\docker_data.vhdx'
Remove-Item $note -ErrorAction SilentlyContinue
if (-not (Test-Path $csv)) { 'time,free_gb,docker_disk_gb,reads_gb,state' | Set-Content $csv -Encoding ascii }

function Get-FolderGB($path) {
    if (-not (Test-Path $path)) { return 0 }
    $sum = (Get-ChildItem $path -Recurse -File -Force -ErrorAction SilentlyContinue | Measure-Object Length -Sum).Sum
    return [math]::Round($sum / 1GB, 1)
}

$tick = 0
$readsGB = 0
while ($true) {
    $free = [math]::Round((Get-PSDrive $Drive).Free / 1GB, 1)
    $image = if (Test-Path $vhdx) { [math]::Round((Get-Item $vhdx).Length / 1GB, 1) } else { 0 }
    if ($tick % 4 -eq 0) { $readsGB = Get-FolderGB $reads }
    $state = if ($free -lt $StopBelowGB) { 'STOP' } elseif ($free -lt $WarnBelowGB) { 'WARN' } else { 'ok' }
    ('{0},{1},{2},{3},{4}' -f (Get-Date -Format 's'), $free, $image, $readsGB, $state) | Add-Content $csv -Encoding ascii
    if ($state -eq 'STOP') {
        $ids = @()
        try {
            $ids += @(docker ps -q --filter 'label=com.docker.compose.service=engine')
            foreach ($each in $ContainerNames) { $ids += @(docker ps -q --filter "name=$each") }
        } catch { }
        $ids = @($ids | Where-Object { $_ })
        if ($ids.Count) { try { docker stop -t 30 $ids | Out-Null } catch { } }
        $text = "{0}: {1}: free space fell to {2} GB, under the {3} GB floor. Stopped {4} container(s). The reads on disk were kept ({5} GB), so a new run carries on from them." -f `
            (Get-Date -Format 's'), $Drive, $free, $StopBelowGB, $ids.Count, $readsGB
        $text | Set-Content $note -Encoding ascii
        exit 2
    }
    $tick++
    Start-Sleep -Seconds $Seconds
}
