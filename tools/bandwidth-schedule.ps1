# Enforces a daily download bandwidth schedule using application-level aria2c limits via outputs/.download_limit_kbps.
# Default: 07:00-22:00 local time capped at 50 Mbps total, split dynamically across active aria2c downloads;
# 22:00-07:00 local time uncapped (full speed). Also clears any legacy tc ingress qdisc on wallaby-engine-run* containers.
param(
    [int]$DayMbps = 50,
    [int]$Downloads = 6,
    [int]$StartHour = 7,
    [int]$EndHour = 22,
    [int]$PollSeconds = 15,
    [string]$StatusFile = 'outputs\lgt_ageing\out\status.json',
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
$modeFile = Join-Path $repo "outputs\.bandwidth_mode"
$stoppedFile = Join-Path $repo "outputs\.stopped"
$tcImage = "wallaby-tc:latest"
$tcChecked = @{}
$hasTcImage = [bool]((docker images -q $tcImage 2>$null) -join "")
$script:pendingUpTarget = $null
$script:pendingUpCount = 0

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
function Get-ActiveDownloads {
    if (-not $StatusFile -or -not (Test-Path $StatusFile)) { return $Downloads }
    try {
        $item = Get-Item -Path $StatusFile -ErrorAction Stop
        if (((Get-Date) - $item.LastWriteTime).TotalSeconds -ge 180) { return $Downloads }
        $st = (Get-Content -Path $StatusFile -Raw -ErrorAction Stop) | ConvertFrom-Json
        if (-not $st -or -not $st.samples) { return $Downloads }
        $active = 0
        foreach ($prop in $st.samples.PSObject.Properties) {
            $v = $prop.Value
            if ($v -and $v.stage -eq 'reading' -and $v.note -ne 'waiting for disk') {
                $active++
            }
        }
        if ($active -ge 1) { return [math]::Min($Downloads, $active) }
    } catch {}
    return $Downloads
}
function Get-TargetKbps([int]$activeCount = 0) {
    $n = if ($activeCount -gt 0) { $activeCount } else { $Downloads }
    return [math]::Max(100, [int][math]::Floor($DayMbps * 1000000.0 / 8.0 / 1024.0 / [math]::Max(1, $n)))
}
function Read-BandwidthMode {
    if (-not (Test-Path $modeFile)) { return "scheduled" }
    try {
        $v = (Get-Content -Path $modeFile -Raw -ErrorAction Stop).Trim().ToLower()
        if ($v -eq "full_24_7" -or $v -eq "scheduled") { return $v }
    } catch {}
    return "scheduled"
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
    $lines = docker ps --filter "status=running" --format "{{.ID}} {{.Names}} {{.Image}}" 2>$null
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
    $mode = Read-BandwidthMode
    $window = if ($mode -eq "full_24_7") { "FULL 24/7 (uncapped)" } elseif (Is-Daytime) { "DAYTIME (${StartHour}:00-${EndHour}:00) -> capped at ${DayMbps} Mbps" } else { "NIGHTTIME (${EndHour}:00-${StartHour}:00) -> uncapped full speed" }
    "bandwidth-schedule: $(if ($alive) { 'running (pid ' + (Get-Content $pidFile) + ')' } else { 'NOT running' }) | mode=$mode | $window"
    $cur = Read-LimitFile
    $active = Get-ActiveDownloads
    if ($cur -and $cur -match '^\d+$') {
        $aggMbps = [math]::Round(([int]$cur * 8.0 * 1024.0 * [math]::Max(1, $active)) / 1000000.0, 2)
        "aria2c limit file: $cur KB/s per process (~$aggMbps Mbps across $active active / $Downloads max downloads)"
    } else {
        "aria2c limit file: absent (uncapped full speed; $active active / $Downloads max downloads)"
    }
    $cids = Get-EngineContainers
    if (-not $cids.Count) {
        "engine containers: none running"
    } else {
        foreach ($cid in $cids) {
            $tcState = if (-not $hasTcImage) { "tc image absent (skipped)" } elseif (Has-Ingress $cid) { "INGRESS PRESENT (legacy tc)" } else { "tc ingress: clean" }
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
    if ($hasTcImage) {
        foreach ($cid in (Get-EngineContainers)) {
            if ($tcChecked.ContainsKey($cid)) { continue }
            if (Has-Ingress $cid) {
                if (Clear-Cap $cid) {
                    Say "[TC-CLEAR] removed legacy tc ingress qdisc from $cid"
                    $tcChecked[$cid] = $true
                } else {
                    Say "[WARN] failed to clear legacy tc ingress qdisc from $cid"
                }
            } else {
                $tcChecked[$cid] = $true
            }
        }
    }
    $mode = Read-BandwidthMode
    if ($mode -eq "full_24_7") {
        if (Test-Path $limitFile) {
            Remove-Item -Path $limitFile -Force -ErrorAction SilentlyContinue
            Say "[UNCAP] removed outputs/.download_limit_kbps (full_24_7 mode)"
        }
        return
    }
    if (Is-Daytime) {
        $active = Get-ActiveDownloads
        $perProcKbps = Get-TargetKbps $active
        $cur = Read-LimitFile
        $curInt = if ($cur -and $cur -match '^\d+$') { [int]$cur } else { $null }
        if ($null -eq $curInt -or $perProcKbps -lt $curInt) {
            Write-LimitFile $perProcKbps
            $script:pendingUpTarget = $null
            $script:pendingUpCount = 0
            Say "[CAP] set outputs/.download_limit_kbps=$perProcKbps KB/s (~${DayMbps} Mbps across $active active / $Downloads max downloads, ${StartHour}:00-${EndHour}:00)"
        } elseif ($perProcKbps -gt $curInt) {
            if ($Once) {
                Write-LimitFile $perProcKbps
                $script:pendingUpTarget = $null
                $script:pendingUpCount = 0
                Say "[CAP] set outputs/.download_limit_kbps=$perProcKbps KB/s (~${DayMbps} Mbps across $active active / $Downloads max downloads, ${StartHour}:00-${EndHour}:00)"
            } else {
                if ($script:pendingUpTarget -eq $perProcKbps) {
                    $script:pendingUpCount++
                } else {
                    $script:pendingUpTarget = $perProcKbps
                    $script:pendingUpCount = 1
                }
                if ($script:pendingUpCount -ge 2) {
                    Write-LimitFile $perProcKbps
                    $script:pendingUpTarget = $null
                    $script:pendingUpCount = 0
                    Say "[CAP] set outputs/.download_limit_kbps=$perProcKbps KB/s (~${DayMbps} Mbps across $active active / $Downloads max downloads, ${StartHour}:00-${EndHour}:00)"
                }
            }
        } else {
            $script:pendingUpTarget = $null
            $script:pendingUpCount = 0
        }
    } else {
        $script:pendingUpTarget = $null
        $script:pendingUpCount = 0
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
    # WARNING: On Windows, calling Start-Process inside a short-lived tool/shell command risks Job Object cleanup
    # killing the child when that parent exits. Launch with -Run in a persistent/IsDaemon shell instead.
    $p = Start-Process powershell -WindowStyle Hidden -PassThru -ArgumentList @(
        "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", "`"$PSCommandPath`"",
        "-Run", "-DayMbps", $DayMbps, "-Downloads", $Downloads, "-StartHour", $StartHour, "-EndHour", $EndHour, "-PollSeconds", $PollSeconds, "-StatusFile", $StatusFile
    )
    Start-Sleep -Seconds 2
    "started bandwidth-schedule pid $($p.Id); log: $logFile"
    return
}

Set-Content -Path $pidFile -Value $PID -Encoding ascii
Say "bandwidth-schedule started (pid $PID, day=${DayMbps}Mbps/${Downloads}dl ${StartHour}:00-${EndHour}:00, poll=${PollSeconds}s)"
try {
    while ($true) {
        if (Test-Path $stoppedFile) { Say "stopped flag present: exiting"; break }
        Step-Schedule
        Start-Sleep -Seconds $PollSeconds
    }
} finally {
    Remove-Item $pidFile -ErrorAction SilentlyContinue
}
