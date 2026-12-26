# Enforces a daily download bandwidth schedule using application-level aria2c limits via outputs/.download_limit_kbps.
# Default: 07:00-23:00 local time capped at 50 Mbps total across $Downloads concurrent aria2c processes;
# 23:00-07:00 local time uncapped (full speed). Also clears any legacy tc ingress qdisc on wallaby-engine-run* containers.
param(
    [int]$DayMbps = 50,
    [int]$Downloads = 6,
    [int]$StartHour = 7,
    [int]$EndHour = 23,
    [int]$PollSeconds = 30,
    [switch]$Run,
    [switch]$Once,
    [switch]$Status,
    [switch]$Stop
)

$ErrorActionPreference = "Continue"
$repo = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
Set-Location $repo
$stateDir = Join-Path $repo "outputs\queue"
New-Item -ItemType Directory -Force $stateDir | Out-Null
$pidFile = Join-Path $stateDir "bandwidth-schedule.pid"
$logFile = Join-Path $stateDir "bandwidth-schedule.log"
$limitFile = Join-Path $repo "outputs\.download_limit_kbps"
$tcImage = "wallaby-tc:latest"

function Say($msg) {
    $line = "{0:yyyy-MM-dd HH:mm:ss}  {1}" -f (Get-Date), $msg
    Add-Content -Path $logFile -Value $line
    Write-Host $line
}
function Alive($id) { [bool]($id -and (Get-Process -Id ([int]$id) -ErrorAction SilentlyContinue)) }
function Is-Daytime {
    $h = (Get-Date).Hour
    if ($StartHour -lt $EndHour) { return ($h -ge $StartHour) -and ($h -lt $EndHour) }
    return ($h -ge $StartHour) -or ($h -lt $EndHour)
}
function Get-TargetKbps {
    return [math]::Max(100, [int][math]::Floor($DayMbps * 1000000.0 / 8.0 / 1024.0 / [math]::Max(1, $Downloads)))
}
function Read-LimitFile {
    if (-not (Test-Path $limitFile)) { return $null }
    try { return (Get-Content -Path $limitFile -Raw -ErrorAction Stop).Trim() } catch { return $null }
}
function Write-LimitFile($kbps) {
    $dir = Split-Path -Parent $limitFile
    New-Item -ItemType Directory -Force $dir | Out-Null
    $tmp = "$limitFile.tmp"
    Set-Content -Path $tmp -Value "$kbps" -Encoding ascii
    Move-Item -Path $tmp -Destination $limitFile -Force
}
function Get-EngineContainers {
    $lines = docker ps --format "{{.ID}} {{.Names}} {{.Image}}" 2>$null
    $ids = @()
    foreach ($ln in $lines) {
        if (-not $ln) { continue }
        $parts = $ln -split "\s+", 3
        if ($parts.Count -lt 3) { continue }
        $cid, $cname = $parts[0], $parts[1]
        if ($cname -eq "wallaby-static") { continue }
        if ($cname -match '^wallaby-engine-run') {
            $ids += $cid
        }
    }
    return $ids
}
function Has-Ingress($cid) {
    $qd = (docker run --rm --net="container:$cid" --cap-add=NET_ADMIN $tcImage sh -c "tc qdisc show dev eth0 2>/dev/null" 2>$null) -join "`n"
    return ($qd -match "qdisc ingress")
}
function Clear-Cap($cid) {
    docker run --rm --net="container:$cid" --cap-add=NET_ADMIN $tcImage sh -c "tc qdisc del dev eth0 ingress 2>/dev/null || true" 2>&1 | Out-Null
    return ($LASTEXITCODE -eq 0)
}

if ($Status) {
    $alive = (Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))
    $window = if (Is-Daytime) { "DAYTIME (${StartHour}:00-${EndHour}:00) -> capped at ${DayMbps} Mbps" } else { "NIGHTTIME (${EndHour}:00-${StartHour}:00) -> uncapped full speed" }
    "bandwidth-schedule: $(if ($alive) { 'running (pid ' + (Get-Content $pidFile) + ')' } else { 'NOT running' }) | $window"
    $cur = Read-LimitFile
    if ($cur -and $cur -match '^\d+$') {
        $aggMbps = [math]::Round(([int]$cur * 8.0 * [math]::Max(1, $Downloads)) / 1000.0, 2)
        "aria2c limit file: $cur KB/s per process (~$aggMbps Mbps across $Downloads downloads)"
    } else {
        "aria2c limit file: absent (uncapped full speed)"
    }
    $cids = Get-EngineContainers
    if (-not $cids.Count) {
        "engine containers: none running"
    } else {
        foreach ($cid in $cids) {
            $tcState = if (Has-Ingress $cid) { "INGRESS PRESENT (legacy tc)" } else { "tc ingress: clean" }
            "  $cid : $tcState"
        }
    }
    if (Test-Path $logFile) {
        "last log lines:"
        Get-Content $logFile -Tail 8 | ForEach-Object { "  $_" }
    }
    return
}

if ($Stop) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))) {
        Stop-Process -Id ([int](Get-Content $pidFile)) -Force
        "stopped bandwidth-schedule"
    } else {
        "bandwidth-schedule was not running"
    }
    Remove-Item $pidFile -ErrorAction SilentlyContinue
    Say "stopped by hand"
    return
}

function Step-Schedule {
    foreach ($cid in (Get-EngineContainers)) {
        if (Has-Ingress $cid) {
            if (Clear-Cap $cid) {
                Say "[TC-CLEAR] removed legacy tc ingress qdisc from $cid"
            } else {
                Say "[WARN] failed to clear legacy tc ingress qdisc from $cid"
            }
        }
    }
    if (Is-Daytime) {
        $perProcKbps = Get-TargetKbps
        $cur = Read-LimitFile
        if ($cur -ne "$perProcKbps") {
            Write-LimitFile $perProcKbps
            Say "[CAP] set outputs/.download_limit_kbps=$perProcKbps KB/s (~${DayMbps} Mbps across $Downloads downloads, ${StartHour}:00-${EndHour}:00)"
        }
    } else {
        if (Test-Path $limitFile) {
            Remove-Item -Path $limitFile -Force -ErrorAction SilentlyContinue
            Say "[UNCAP] removed outputs/.download_limit_kbps (full speed ${EndHour}:00-${StartHour}:00)"
        }
    }
}

if ($Once) {
    Step-Schedule
    return
}

if (-not $Run) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))) {
        "already running, pid " + (Get-Content $pidFile)
        return
    }
    $p = Start-Process powershell -WindowStyle Hidden -PassThru -ArgumentList @(
        "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", "`"$PSCommandPath`"",
        "-Run", "-DayMbps", $DayMbps, "-Downloads", $Downloads, "-StartHour", $StartHour, "-EndHour", $EndHour, "-PollSeconds", $PollSeconds
    )
    Start-Sleep -Seconds 2
    "started bandwidth-schedule pid $($p.Id); log: $logFile"
    return
}

Set-Content -Path $pidFile -Value $PID -Encoding ascii
Say "bandwidth-schedule started (pid $PID, day=${DayMbps}Mbps/${Downloads}dl ${StartHour}:00-${EndHour}:00, poll=${PollSeconds}s)"
try {
    while ($true) {
        Step-Schedule
        Start-Sleep -Seconds $PollSeconds
    }
} finally {
    Remove-Item $pidFile -ErrorAction SilentlyContinue
}
