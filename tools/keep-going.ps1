# Keeps this PC processing public genomes, with no limit: runs every queue file in datasets\queue (in name order), asks tools\find_wgs.py for more when
# the queue is empty, and halts by itself only when the machine is in trouble (kernel memory, free memory or disk), writing outputs\queue\HALTED.txt.
#
#   .\tools\keep-going.ps1            start it in the background (if it is not already running)
#   .\tools\keep-going.ps1 -Status    one screen of how it is doing (reads only)
#   .\tools\keep-going.ps1 -Stop      stop it and the engine container (finished samples are kept; a start resumes)
#
# After a halt: deal with the cause (usually restart Windows: the kernel non-paged pool only comes back that way), delete outputs\queue\HALTED.txt, start again.
# Each batch is run with the settings the 32-genome run was agreed with: 14 threads, an 8 GB budget, 150 GB of reads in flight, SRA files from NCBI's open copy.
# A batch that did not complete (a crash, a stopped container) is tried again up to 3 times; a sample that fails stays failed in its page and the queue moves on.
param([switch]$Status, [switch]$Stop, [switch]$Run, [switch]$StopWhenEmpty, [string]$Dataset = 'virus_wgs', [string]$QueueDir = 'datasets\queue', [int]$Threads = 32, [double]$DiskGB = 1000, [int]$Downloads = 6, [int]$InFlight = 14, [string]$ArchiveMount = '', [string]$ArchiveDir = '')
$ErrorActionPreference = 'Continue'
$repo = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
Set-Location $repo
$state = Join-Path $repo 'outputs\queue'
New-Item -ItemType Directory -Force $state, (Join-Path $repo 'datasets\queue\done') | Out-Null
$log = Join-Path $state 'keep-going.log'
$pidFile = Join-Path $state 'keep-going.pid'
$halt = Join-Path $state 'HALTED.txt'
$pausedFile = Join-Path $repo 'outputs\.paused'
$stoppedFile = Join-Path $repo 'outputs\.stopped'
function Say($t) { ('{0:yyyy-MM-dd HH:mm:ss}  {1}' -f (Get-Date), $t) | Add-Content $log }
function Alive($id) { [bool]($id -and (Get-Process -Id ([int]$id) -ErrorAction SilentlyContinue)) }
function Wait-IfPaused {
    $logged = $false
    while ((Test-Path $pausedFile) -and -not (Test-Path $stoppedFile)) {
        if (-not $logged) { Say 'paused (outputs/.paused): waiting quietly'; $logged = $true }
        Start-Sleep -Seconds 10
    }
    if ($logged -and -not (Test-Path $stoppedFile)) { Say 'resumed (outputs/.paused removed)' }
}
function Engine { @(docker ps -q --filter 'label=com.docker.compose.service=engine' 2>$null | Where-Object { $_ }) }
function AvailGB {
    try { return (Get-Counter '\Memory\Available MBytes').CounterSamples[0].CookedValue / 1024 }
    catch { return (Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB }
}
function Trouble {
    $pool = (Get-Counter '\Memory\Pool Nonpaged Bytes').CounterSamples[0].CookedValue / 1GB
    $avail = AvailGB
    $disk = (Get-PSDrive C).Free / 1GB
    if ($pool -gt 30) { return ('the kernel non-paged pool is {0:N0} GB (only a restart of Windows returns it)' -f $pool) }
    if ($disk -lt 150) { return ('C: has only {0:N0} GB free' -f $disk) }
    if ($avail -lt 3) { return ('available memory is {0:N1} GB' -f $avail) }
    return $null
}

if ($Status) {
    $alive = (Test-Path $pidFile) -and (Alive (Get-Content $pidFile))
    "runner: $(if ($alive) { 'running' } else { 'NOT running' });  engine container: $(if ((Engine).Count -gt 0) { 'running' } else { 'none' })"
    if (Test-Path $halt) { 'HALTED: ' + (Get-Content $halt -Raw).Trim() }
    $qp = Join-Path $repo $QueueDir
    $left = @(Get-ChildItem $qp -Filter *.toml -File -ErrorAction SilentlyContinue)
    "queue ($QueueDir): $($left.Count) files waiting ($(($left | Select-Object -First 3 | ForEach-Object { $_.BaseName }) -join ', ')), $(@(Get-ChildItem (Join-Path $qp 'done') -Filter *.toml -ErrorAction SilentlyContinue).Count) done"
    $sf = Get-ChildItem outputs -Directory | ForEach-Object { Get-Item (Join-Path $_.FullName 'out\status.json') -ErrorAction SilentlyContinue } | Sort-Object LastWriteTime -Descending | Select-Object -First 1
    if ($sf) { $s = Get-Content $sf.FullName -Raw | ConvertFrom-Json; $n = @($s.samples.PSObject.Properties); "current batch $($sf.Directory.Parent.Name): $(@($n | Where-Object { $_.Value.stage -eq 'done' }).Count) of $($n.Count) samples done, $(@($n | Where-Object { $_.Value.stage -eq 'failed' }).Count) failed; status.json $([math]::Round(((Get-Date) - $sf.LastWriteTime).TotalMinutes, 1)) min old" }
    $archInfo = ''
    if ($ArchiveMount -and (Test-Path $ArchiveMount)) {
        $drv = (Get-Item $ArchiveMount).PSDrive
        $archInfo = ";  archive ${ArchiveMount} ({0:N0} GB free)" -f ($drv.Free / 1GB)
    }
    "C: free {0:N0} GB;  available memory {1:N1} GB;  kernel non-paged pool {2:N1} GB$archInfo" -f ((Get-PSDrive C).Free / 1GB), (AvailGB), ((Get-Counter '\Memory\Pool Nonpaged Bytes').CounterSamples[0].CookedValue / 1GB)
    'last log lines:'; if (Test-Path $log) { Get-Content $log -Tail 5 | ForEach-Object { '  ' + $_ } }
    return
}
if ($Stop) {
    $cs = Engine
    if ($cs.Count -gt 0) {
        foreach ($c in $cs) { docker stop $c | Out-Null; "stopped the engine container $c" }
    }
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile))) { Stop-Process -Id ([int](Get-Content $pidFile)) -Force; 'stopped the runner' } else { 'the runner was not running' }
    Remove-Item $pidFile -ErrorAction SilentlyContinue; Say 'stopped by hand'
    return
}
if (-not $Run) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile))) { 'already running, pid ' + (Get-Content $pidFile); return }
    if (Test-Path $halt) { 'HALTED: ' + (Get-Content $halt -Raw).Trim() + "`nDeal with the cause, delete $halt, then start again."; return }
    $extraArgs = if ($StopWhenEmpty) { @('-StopWhenEmpty') } else { @() }
    if ($ArchiveMount) { $extraArgs += @('-ArchiveMount', $ArchiveMount) }
    if ($ArchiveDir) { $extraArgs += @('-ArchiveDir', $ArchiveDir) }
    # WARNING: On Windows, calling Start-Process inside a short-lived tool/shell command risks Job Object cleanup
    # killing the child when that parent exits. Launch with -Run in a persistent/IsDaemon shell instead.
    $p = Start-Process powershell -WindowStyle Hidden -PassThru -ArgumentList (@('-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', "`"$PSCommandPath`"", '-Run', '-Dataset', $Dataset, '-QueueDir', $QueueDir, '-Threads', $Threads, '-DiskGB', $DiskGB, '-Downloads', $Downloads, '-InFlight', $InFlight) + $extraArgs)
    Start-Sleep -Seconds 2; 'started in the background, pid ' + $p.Id + "; log: $log"
    return
}

# ---- the loop ----
# One dataset, one site: the runs of every queue file are appended to datasets\virus_wgs.toml (the name is kept because the saved scans are filed under it) and the
# run is started again; what is scanned already is reused, so a round costs only the new samples. One results page: outputs\virus_wgs\out\index.html.
$master = "datasets/$Dataset.toml"
$name = $Dataset
$queuePath = Join-Path $repo $QueueDir
New-Item -ItemType Directory -Force $queuePath, (Join-Path $queuePath 'done') | Out-Null
function Pending {
    $sf = "outputs\$name\out\status.json"
    if (-not (Test-Path $sf)) { return $false }
    try { $s = Get-Content $sf -Raw | ConvertFrom-Json; return (@($s.samples.PSObject.Properties | Where-Object { $_.Value.stage -notin 'done', 'failed' }).Count -gt 0) } catch { return $false }
}
function Clean-StaleReads {
    $legacyRoot = Join-Path $repo 'outputs\.reads'
    if (Test-Path $legacyRoot) {
        foreach ($d in @(Get-ChildItem $legacyRoot -Directory -ErrorAction SilentlyContinue | Where-Object { $_.Name -ne $name })) {
            $bytes = (Get-ChildItem $d.FullName -Recurse -File -ErrorAction SilentlyContinue | Measure-Object Length -Sum).Sum
            Remove-Item -Path $d.FullName -Recurse -Force -ErrorAction SilentlyContinue
            if (-not (Test-Path $d.FullName)) { Say ("auto-clean: removed legacy outputs/.reads/$($d.Name) ({0:N1} GB)" -f ($bytes / 1GB)) }
        }
        if (@(Get-ChildItem $legacyRoot -Force -ErrorAction SilentlyContinue).Count -eq 0) {
            Remove-Item -Path $legacyRoot -Force -ErrorAction SilentlyContinue
        }
    }
    $sf = Join-Path $repo "outputs\$name\out\status.json"
    $dockerOk = [bool]((docker info --format '{{.ServerVersion}}' 2>$null) -join '')
    if ($dockerOk -and (Test-Path $sf)) {
        try {
            $st = Get-Content $sf -Raw | ConvertFrom-Json
            $doneNames = @($st.samples.PSObject.Properties | Where-Object { $_.Value.stage -eq 'done' } | ForEach-Object { $_.Name })
            $activeNames = @()
            $masterPath = Join-Path $repo $master
            if (Test-Path $masterPath) {
                $mTxt = Get-Content $masterPath -Raw -ErrorAction SilentlyContinue
                if ($mTxt) {
                    foreach ($mm in [regex]::Matches($mTxt, '(?m)^\s*(?:accession|name)\s*=\s*"([^"]+)"')) {
                        $val = $mm.Groups[1].Value
                        if ($val -and $val -ne $name) { $activeNames += $val }
                    }
                }
            }
            $payload = (@{ dataset = $name; done = $doneNames; active = $activeNames } | ConvertTo-Json -Compress)
            $cleanPy = @'
import json, shutil, sys
from pathlib import Path
data = json.loads(sys.stdin.buffer.read().decode("utf-8-sig"))
ds = data["dataset"]
done = set(data.get("done") or ())
active = set(data.get("active") or ())
root = Path("/work/reads")
def dir_bytes(p):
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file()) if p.is_dir() else (p.stat().st_size if p.is_file() else 0)
freed = 0
removed = []
if root.exists():
    for sub in sorted(root.iterdir()):
        if not sub.is_dir():
            continue
        if sub.name != ds:
            freed += dir_bytes(sub)
            shutil.rmtree(sub, ignore_errors=True)
            removed.append(sub.name)
        else:
            for sdir in sorted(sub.iterdir()):
                if sdir.is_dir() and (sdir.name in done or (active and sdir.name not in active)):
                    freed += dir_bytes(sdir)
                    shutil.rmtree(sdir, ignore_errors=True)
                    removed.append(f"{ds}/{sdir.name}")
ds_samples = Path("/work/samples") / ds
if ds_samples.exists():
    for lr_dir in sorted(ds_samples.glob("*/longread")):
        if lr_dir.is_dir():
            freed += dir_bytes(lr_dir)
            shutil.rmtree(lr_dir, ignore_errors=True)
            removed.append(f"samples/{ds}/{lr_dir.parent.name}/longread")
lr_tmp = Path("/work/longread_tmp")
if lr_tmp.exists():
    for child in sorted(lr_tmp.iterdir()):
        freed += dir_bytes(child)
        if child.is_dir():
            shutil.rmtree(child, ignore_errors=True)
        else:
            child.unlink(missing_ok=True)
        removed.append(f"longread_tmp/{child.name}")
if removed:
    print(f"removed {len(removed)} dir(s), freed {freed / 1e9:.1f} GB: " + ", ".join(removed[:6]) + (" ..." if len(removed) > 6 else ""))
'@
            $b64 = [Convert]::ToBase64String([Text.Encoding]::UTF8.GetBytes($cleanPy))
            $res = ($payload | docker run --rm -i -v wallaby_scratch:/work --entrypoint python3 dformoso/wallaby-engine:2026.12 -c "import base64; exec(base64.b64decode('$b64'))" 2>$null) -join ' '
            if ($res) { Say "auto-clean /work/reads: $res" }
        } catch {
            Say "auto-clean /work/reads skipped: $($_.Exception.Message)"
        }
    }
}
Set-Content $pidFile $PID -Encoding ascii
Say "keep-going started (pid $PID)"
$attempts = 0; $giveUp = $false; $finalStuck = 0
while ($true) {
    if (Test-Path $stoppedFile) { Say 'stopped flag (outputs/.stopped) present: exiting cleanly'; break }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { Say 'stopped flag (outputs/.stopped) present: exiting cleanly'; break }
    if (Test-Path $halt) { Say ('halted: ' + (Get-Content $halt -Raw).Trim()); break }
    Clean-StaleReads
    $why = Trouble
    if ($why) { Set-Content $halt ("$(Get-Date -Format s) $why"); Say "HALT before a round: $why"; break }
    $dockerVer = (docker info --format '{{.ServerVersion}}' 2>$null) -join ''
    if (-not $dockerVer) {
        Say 'Docker daemon not reachable: sleeping 60s without advancing queue'
        Start-Sleep -Seconds 60
        continue
    }
    if ($giveUp -or -not (Pending)) {
        $next = Get-ChildItem $queuePath -Filter *.toml -File | Sort-Object Name | Select-Object -First 1
        if (-not $next) {
            if (Pending) {
                $finalStuck++
                if ($finalStuck -le 6) {
                    Say "final queue batch still has pending/protected runs (retry round $finalStuck/6): sleeping 120s"
                    $giveUp = $false; $attempts = 0
                    Start-Sleep -Seconds 120
                    continue
                }
                if ($StopWhenEmpty) { Say 'final batch still had pending runs after 6 retry rounds (-StopWhenEmpty): stopping'; break }
                Say 'final batch stuck after 6 retry rounds: sleeping 12 hours'
                $giveUp = $false; $attempts = 0; $finalStuck = 0
                Start-Sleep -Seconds 43200
                continue
            }
            if ($StopWhenEmpty) { Say 'the queue is empty and -StopWhenEmpty is set: milestone complete'; break }
            Say 'the queue is empty: looking for more runs'
            if (Test-Path tools\find_wgs.py) { & python3.14 tools\find_wgs.py --out $QueueDir --max 100 2>&1 | ForEach-Object { Say "  find_wgs: $_" } }
            $next = Get-ChildItem $queuePath -Filter *.toml -File | Sort-Object Name | Select-Object -First 1
            if (-not $next) { Say 'nothing new found: sleeping 12 hours'; Start-Sleep -Seconds 43200; continue }
        }
        Say ('adding ' + $next.Name + ' to the dataset: ' + ((& python3.14 tools\append_runs.py $master $next.FullName) -join ' '))
        Move-Item $next.FullName (Join-Path $queuePath "done\$($next.Name)") -Force
        $attempts = 0; $giveUp = $false; $finalStuck = 0
    }
    $attempts++
    Say "starting the run of $name (attempt $attempts of this round)"
    $bash = 'C:\Program Files\Git\bin\bash.exe'
    $dropProc = $null
    if (Test-Path $bash) { $dropProc = Start-Process $bash -ArgumentList 'outputs/overnight/dropcache_loop.sh' -WindowStyle Hidden -PassThru }
    $guard = Start-Job -ArgumentList $halt -ScriptBlock {
        param($halt)
        function Get-AvailGB {
            try { return (Get-Counter '\Memory\Available MBytes').CounterSamples[0].CookedValue / 1024 }
            catch { return (Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB }
        }
        $low = 0
        while ($true) {
            Start-Sleep -Seconds 300
            $pool = (Get-Counter '\Memory\Pool Nonpaged Bytes').CounterSamples[0].CookedValue / 1GB
            $avail = Get-AvailGB
            $disk = (Get-PSDrive C).Free / 1GB
            if ($avail -lt 3) {
                $ecs = @(docker ps -q --filter 'label=com.docker.compose.service=engine' 2>$null | Where-Object { $_ })
                if ($ecs.Count -gt 0) {
                    foreach ($ec in $ecs) { docker exec $ec sh /wallaby/outputs/overnight/dropcache.sh 2>$null | Out-Null }
                    Start-Sleep -Seconds 3
                    $avail = Get-AvailGB
                }
            }
            if ($avail -lt 3) { $low++ } else { $low = 0 }
            $why = $null
            if ($pool -gt 30) { $why = "the kernel non-paged pool is $([int]$pool) GB" } elseif ($disk -lt 150) { $why = "C: has only $([int]$disk) GB free" } elseif ($low -ge 3) { $why = 'available memory stayed under 3 GB for 15 minutes' }
            if ($why) {
                Set-Content $halt "$(Get-Date -Format s) $why"
                $cs = @(docker ps -q --filter 'label=com.docker.compose.service=engine' 2>$null | Where-Object { $_ })
                foreach ($c in $cs) { docker stop $c | Out-Null }
                break
            }
        }
    }
    $osMem = Get-CimInstance Win32_OperatingSystem
    $totalHostGB = [math]::Floor($osMem.TotalVisibleMemorySize / 1MB)
    $poolGB = try { [math]::Ceiling((Get-Counter '\Memory\Pool Nonpaged Bytes').CounterSamples[0].CookedValue / 1GB) } catch { 0 }
    $dockerBytes = [double]((docker info --format '{{.MemTotal}}' 2>$null) -join '')
    $dockerVMGB = if ($dockerBytes -gt 0) { [math]::Floor($dockerBytes / 1GB) } else { 31 }
    # Reserve 15 GB (on >=48 GB hosts) or 20 GB for Windows + shared apps + sibling archive containers, plus live kernel non-paged pool
    $hostReserve = if ($totalHostGB -ge 48) { 15 } else { 20 }
    $hostSafeCap = [math]::Max(8, $totalHostGB - $poolGB - $hostReserve)
    $dockerCapGB = [math]::Max(8, [math]::Min($dockerVMGB - 2, $hostSafeCap))
    $memBudget = [math]::Max(8, $dockerCapGB - 4)
    $env:WALLABY_MEM_LIMIT = "$([math]::Min($dockerVMGB - 1, $memBudget + 2))g"
    $gpuTag = (docker images -q dformoso/wallaby-engine:2026.12-gpu 2>$null) -join ''
    if ($gpuTag) { $env:WALLABY_ENGINE_IMAGE = 'dformoso/wallaby-engine:2026.12-gpu' }
    $archArgs = @()
    if ($ArchiveMount) {
        $env:WALLABY_ARCHIVE_MOUNT = $ArchiveMount
        $targetArch = if ($ArchiveDir) { $ArchiveDir } else { '/archive' }
        $archArgs = @('--archive-dir', $targetArch)
    } elseif ($ArchiveDir) {
        $archArgs = @('--archive-dir', $ArchiveDir)
    }
    if (Test-Path $stoppedFile) { Say 'stopped flag (outputs/.stopped) present before launch: exiting cleanly'; break }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { Say 'stopped flag (outputs/.stopped) present after pause: exiting cleanly'; break }
    Say "using threads=$Threads memory_gb=$memBudget (container limit $($env:WALLABY_MEM_LIMIT), pool_gb=$poolGB, host_cap=$hostSafeCap) disk_gb=$DiskGB downloads=$Downloads in_flight=$InFlight image=$($env:WALLABY_ENGINE_IMAGE) archive=$($ArchiveMount)->$($ArchiveDir)"
    try {
        & .\wallaby.ps1 run $master --source sra --reads-dir /work/reads --disk-gb $DiskGB --threads $Threads --memory-gb $memBudget --downloads $Downloads --in-flight $InFlight --gate auto --out "outputs/$name/out" @archArgs 2>&1 | Add-Content (Join-Path $state "$name.log")
    } finally {
        Stop-Job $guard -ErrorAction SilentlyContinue; Remove-Job $guard -Force -ErrorAction SilentlyContinue
        if ($dropProc -and -not $dropProc.HasExited) {
            Stop-Process -Id $dropProc.Id -Force -ErrorAction SilentlyContinue
        }
    }
    if (Test-Path $stoppedFile) { Say 'stopped flag (outputs/.stopped) present after run: exiting cleanly'; break }
    if (Test-Path $pausedFile) { Wait-IfPaused; continue }
    if (Test-Path $halt) { Say ('halted during the run: ' + (Get-Content $halt -Raw).Trim()); break }
    $retryNeeded = $false
    $swappedCount = 0
    $statusPath = "outputs\$name\out\status.json"
    if ((Test-Path $statusPath) -and (Test-Path 'tools\replace_failed_lgt.py')) {
        $hasFailed = $false
        try {
            $st = Get-Content $statusPath -Raw | ConvertFrom-Json
            $hasFailed = (@($st.samples.PSObject.Properties | Where-Object { $_.Value.stage -eq 'failed' }).Count -gt 0)
        } catch { $hasFailed = $false }
        if ($hasFailed) {
            $repArgs = @('tools\replace_failed_lgt.py', '--dataset', $name)
            if (($name -eq 'lgt_ageing') -and (Test-Path 'datasets\queue_lgt_phase2')) { $repArgs += @('--reserve-dir', 'datasets\queue_lgt_phase2') }
            $repErrFile = Join-Path $state "$name.replace_err.tmp"
            $repOut = (& python3.14 @repArgs 2> $repErrFile) -join ' '
            $repErrText = ''
            if (Test-Path $repErrFile) {
                $repErrText = ((Get-Content $repErrFile -Raw -ErrorAction SilentlyContinue) + '').Trim()
                Remove-Item $repErrFile -ErrorAction SilentlyContinue
            }
            Say ("failed-sample check: $repOut" + $(if ($repErrText) { " [stderr: $repErrText]" } else { '' }))
            try {
                $repJson = $repOut | ConvertFrom-Json
                $retryNeeded = [bool]$repJson.needs_retry
                $swappedCount = @($repJson.replaced).Count
            } catch { $retryNeeded = $false }
        }
    }
    if ((Pending) -or $retryNeeded) {
        if ($swappedCount -gt 0) {
            Say "replaced $swappedCount failed sample(s) with reserve accession(s): resetting attempt counter and retrying"
            $attempts = 0; $finalStuck = 0
            Start-Sleep -Seconds 30
        } elseif ($attempts -ge 3) {
            Say 'samples still unfinished after 3 attempts: moving on to the next batch'; $giveUp = $true
        } else {
            Say 'the run did not complete: trying again'; Start-Sleep -Seconds 60
        }
    } else { $finalStuck = 0; Say 'the round is complete' }
}
Remove-Item $pidFile -ErrorAction SilentlyContinue
Say 'keep-going ended'