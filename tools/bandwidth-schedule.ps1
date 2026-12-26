# Enforces a daily download bandwidth schedule on all running Wallaby engine containers via tc ingress policing.
# Default: 07:00-23:00 local time capped at 50 Mbps; 23:00-07:00 local time uncapped (full speed).
# Leaves wallaby-static (local HTTP server) untouched and automatically caps new batch containers spawned by keep-going.ps1.
param(
    [int]$DayMbps = 50,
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
function Get-EngineContainers {
    $lines = docker ps --format "{{.ID}} {{.Names}} {{.Image}}" 2>$null
    $ids = @()
    foreach ($ln in $lines) {
        if (-not $ln) { continue }
        $parts = $ln -split "\s+", 3
        if ($parts.Count -lt 3) { continue }
        $cid, $cname, $cimg = $parts[0], $parts[1], $parts[2]
        if ($cname -eq "wallaby-static") { continue }
        if ($cname -match '^wallaby-engine-run' -or $cimg -match 'wallaby-engine') {
            $ids += $cid
        }
    }
    return $ids
}
function Get-CapText($cid) {
    return (docker run --rm --net="container:$cid" --cap-add=NET_ADMIN $tcImage sh -c "tc filter show dev eth0 parent ffff: 2>/dev/null" 2>$null) -join "`n"
}
function Has-Ingress($cid) {
    $qd = (docker run --rm --net="container:$cid" --cap-add=NET_ADMIN $tcImage sh -c "tc qdisc show dev eth0 2>/dev/null" 2>$null) -join "`n"
    return ($qd -match "qdisc ingress")
}
function Is-CappedAtRate($filterText) {
    if (-not $filterText) { return $false }
    $kbit = $DayMbps * 1000
    return ($filterText -match "rate\s+(${DayMbps}Mbit|${kbit}Kbit)" )
}
function Apply-Cap($cid) {
    $cmd = "tc qdisc del dev eth0 ingress 2>/dev/null || true; tc qdisc add dev eth0 handle ffff: ingress && tc filter add dev eth0 parent ffff: protocol all prio 1 u32 match u32 0 0 police rate ${DayMbps}mbit burst 1m drop flowid :1"
    docker run --rm --net="container:$cid" --cap-add=NET_ADMIN $tcImage sh -c $cmd 2>&1 | Out-Null
    return ($LASTEXITCODE -eq 0)
}
function Clear-Cap($cid) {
    docker run --rm --net="container:$cid" --cap-add=NET_ADMIN $tcImage sh -c "tc qdisc del dev eth0 ingress 2>/dev/null || true" 2>&1 | Out-Null
    return ($LASTEXITCODE -eq 0)
}

if ($Status) {
    $alive = (Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))
    $window = if (Is-Daytime) { "DAYTIME (${StartHour}:00-${EndHour}:00) -> capped at ${DayMbps} Mbps" } else { "NIGHTTIME (${EndHour}:00-${StartHour}:00) -> uncapped full speed" }
    "bandwidth-schedule: $(if ($alive) { 'running (pid ' + (Get-Content $pidFile) + ')' } else { 'NOT running' }) | $window"
    $cids = Get-EngineContainers
    if (-not $cids.Count) {
        "engine containers: none running"
    } else {
        foreach ($cid in $cids) {
            $ft = Get-CapText $cid
            $state = if (Is-CappedAtRate $ft) { "CAPPED (${DayMbps} Mbps)" } elseif (Has-Ingress $cid) { "INGRESS (other rate)" } else { "UNCAPPED" }
            "  $cid : $state"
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
    $day = Is-Daytime
    $cids = Get-EngineContainers
    foreach ($cid in $cids) {
        if ($day) {
            $ft = Get-CapText $cid
            if (-not (Is-CappedAtRate $ft)) {
                if (Apply-Cap $cid) {
                    Say "[CAP] applied ${DayMbps}mbit ingress cap to $cid (${StartHour}:00-${EndHour}:00 window)"
                } else {
                    Say "[WARN] failed to apply ${DayMbps}mbit cap to $cid"
                }
            }
        } else {
            if (Has-Ingress $cid) {
                if (Clear-Cap $cid) {
                    Say "[UNCAP] removed ingress cap on $cid (full speed ${EndHour}:00-${StartHour}:00 window)"
                } else {
                    Say "[WARN] failed to remove ingress cap on $cid"
                }
            }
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
        "-Run", "-DayMbps", $DayMbps, "-StartHour", $StartHour, "-EndHour", $EndHour, "-PollSeconds", $PollSeconds
    )
    Start-Sleep -Seconds 2
    "started bandwidth-schedule pid $($p.Id); log: $logFile"
    return
}

Set-Content -Path $pidFile -Value $PID -Encoding ascii
Say "bandwidth-schedule started (pid $PID, day=${DayMbps}Mbps ${StartHour}:00-${EndHour}:00, poll=${PollSeconds}s)"
try {
    while ($true) {
        Step-Schedule
        Start-Sleep -Seconds $PollSeconds
    }
} finally {
    Remove-Item $pidFile -ErrorAction SilentlyContinue
}
