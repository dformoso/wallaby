# Cleanly hands off keep-going.ps1 from Batch 1 to Batch 2 without interrupting the running container.
#
#   .\tools\handoff_batch2.ps1 -OldPid 42704 -OldContainer a1003b48f645
#   .\tools\handoff_batch2.ps1 -Status
#   .\tools\handoff_batch2.ps1 -Stop
#
# Writes a sentinel to outputs\queue\HALTED.txt so the old keep-going.ps1 exits cleanly after Batch 1
# completes instead of starting Batch 2 with cached code. If a real machine-trouble halt overwrites
# HALTED.txt, this watcher leaves HALTED.txt intact and exits without restarting keep-going.ps1.
param(
    [int]$OldPid = 42704,
    [string]$OldContainer = 'a1003b48f645',
    [int]$PollSeconds = 30,
    [string]$Dataset = 'transposon_hgt_300',
    [string]$QueueDir = 'datasets\queue_te',
    [int]$Threads = 32,
    [double]$DiskGB = 1000,
    [int]$Downloads = 6,
    [int]$InFlight = 12,
    [string]$ArchiveMount = 'D:\wallaby_archive',
    [string]$ArchiveDir = '/archive',
    [switch]$Status,
    [switch]$Stop,
    [switch]$Run
)
$ErrorActionPreference = 'Continue'
$repo = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
Set-Location $repo
$state = Join-Path $repo 'outputs\queue'
New-Item -ItemType Directory -Force $state | Out-Null
$pidFile = Join-Path $state 'handoff-batch2.pid'
$logFile = Join-Path $state 'handoff-batch2.log'
$haltFile = Join-Path $state 'HALTED.txt'
$sentinelPrefix = 'SCHEDULED_RESTART_BATCH2:'
$sentinelText = "$sentinelPrefix Clean handoff of keep-going.ps1 after batch 1 finishes"

function Say($t) {
    $line = '{0:yyyy-MM-dd HH:mm:ss}  {1}' -f (Get-Date), $t
    Add-Content -Path $logFile -Value $line
}
function Alive($id) { [bool]($id -and (Get-Process -Id ([int]$id) -ErrorAction SilentlyContinue)) }
function ContainerRunning($cid) {
    if (-not $cid) { return $false }
    $out = (docker ps -q --filter "id=$cid" 2>$null) -join ''
    return [bool]$out
}
function EngineRunning {
    $out = (docker ps -q --filter 'label=com.docker.compose.service=engine' 2>$null) -join ''
    return $out
}
function IsSentinel {
    if (-not (Test-Path $haltFile)) { return $false }
    $txt = (Get-Content $haltFile -Raw -ErrorAction SilentlyContinue)
    return [bool]($txt -and $txt.TrimStart().StartsWith($sentinelPrefix))
}

if ($Status) {
    $alive = (Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))
    "handoff-batch2: $(if ($alive) { 'running (pid ' + (Get-Content $pidFile) + ')' } else { 'NOT running' })"
    if (Test-Path $haltFile) { 'HALTED.txt: ' + (Get-Content $haltFile -Raw).Trim() }
    if (Test-Path $logFile) { Get-Content $logFile -Tail 10 | ForEach-Object { '  ' + $_ } }
    return
}
if ($Stop) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))) {
        Stop-Process -Id ([int](Get-Content $pidFile)) -Force
        'stopped handoff-batch2'
    } else {
        'handoff-batch2 was not running'
    }
    Remove-Item $pidFile -ErrorAction SilentlyContinue
    if (IsSentinel) {
        Remove-Item $haltFile -ErrorAction SilentlyContinue
        'cleared SCHEDULED_RESTART_BATCH2 sentinel'
    }
    Say 'stopped by hand'
    return
}
if (-not $Run) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))) {
        'already running, pid ' + (Get-Content $pidFile)
        return
    }
    if ((Test-Path $haltFile) -and -not (IsSentinel)) {
        'REFUSING to overwrite existing non-sentinel HALTED.txt: ' + (Get-Content $haltFile -Raw).Trim()
        exit 1
    }
    $scriptPath = (Resolve-Path $PSCommandPath).Path
    $argList = @(
        '-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', "`"$scriptPath`"", '-Run',
        '-OldPid', $OldPid, '-OldContainer', $OldContainer, '-PollSeconds', $PollSeconds,
        '-Dataset', $Dataset, '-QueueDir', $QueueDir, '-Threads', $Threads, '-DiskGB', $DiskGB,
        '-Downloads', $Downloads, '-InFlight', $InFlight,
        '-ArchiveMount', "`"$ArchiveMount`"", '-ArchiveDir', $ArchiveDir
    )
    $p = Start-Process powershell -WindowStyle Hidden -PassThru -ArgumentList $argList
    Start-Sleep -Seconds 2
    'started handoff-batch2 in background, pid ' + $p.Id + "; log: $logFile"
    return
}

# ---- watcher loop ----
if ((Test-Path $haltFile) -and -not (IsSentinel)) {
    Say ('ABORT: existing real HALTED.txt found: ' + (Get-Content $haltFile -Raw).Trim())
    exit 1
}

Set-Content -Path $pidFile -Value $PID -Encoding ascii
Set-Content -Path $haltFile -Value $sentinelText -Encoding ascii
$readyToLaunch = $false
Say "handoff-batch2 armed (pid $PID): waiting for old keep-going pid=$OldPid and container=$OldContainer (poll=${PollSeconds}s)"

try {
    while ($true) {
        $oldAlive = Alive $OldPid
        $ctrAlive = ContainerRunning $OldContainer
        if (-not (Test-Path $haltFile)) {
            Say 'ABORT: HALTED.txt was removed externally before old batch finished; exiting without restarting keep-going'
            exit 0
        }
        if (-not (IsSentinel)) {
            Say ('ABORT: real halt overwrote HALTED.txt — leaving it intact! Content: ' + (Get-Content $haltFile -Raw).Trim())
            exit 1
        }
        if (-not $oldAlive -and -not $ctrAlive) {
            break
        }
        Start-Sleep -Seconds $PollSeconds
    }

    Start-Sleep -Seconds 5
    if (-not (IsSentinel)) {
        $cur = if (Test-Path $haltFile) { (Get-Content $haltFile -Raw).Trim() } else { '<missing>' }
        Say "ABORT after exit wait: HALTED.txt is no longer our sentinel ($cur); not restarting keep-going"
        exit 1
    }
    $otherEng = EngineRunning
    if ($otherEng) {
        Say "ABORT: another engine container is already running ($otherEng); clearing sentinel not performed"
        exit 1
    }

    Remove-Item $haltFile -ErrorAction SilentlyContinue
    Say 'old keep-going and Batch-1 container exited cleanly; cleared sentinel HALTED.txt'

    $bf = Join-Path $repo 'tools\backfill_failed.py'
    if (Test-Path $bf) {
        Say "running backfill_failed.py --dataset $Dataset --queue-dir $QueueDir --target 4950 --prune-master"
        & python3.14 $bf --dataset $Dataset --queue-dir $QueueDir --target 4950 --prune-master 2>&1 | ForEach-Object { Say "  backfill: $_" }
    }
    $readyToLaunch = $true
} finally {
    Remove-Item $pidFile -ErrorAction SilentlyContinue
}

if ($readyToLaunch) {
    $kg = Join-Path $repo 'tools\keep-going.ps1'
    $kgArgs = @(
        '-Run', '-Dataset', $Dataset, '-QueueDir', $QueueDir, '-Threads', $Threads, '-DiskGB', $DiskGB,
        '-Downloads', $Downloads, '-InFlight', $InFlight,
        '-ArchiveMount', $ArchiveMount, '-ArchiveDir', $ArchiveDir, '-StopWhenEmpty'
    )
    Say "transitioning in-process to keep-going.ps1 -Run (dataset=$Dataset queue=$QueueDir)"
    & $kg @kgArgs
}
