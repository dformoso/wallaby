param(
    [string]$Manifest = "datasets\addons\lgt_longread_phase1.toml",
    [string]$OutRoot = "outputs\lgt_longread",
    [string]$RoiDir = "D:\wallaby_archive\longread_roi",
    [int]$Threads = 10,
    [string]$Accession = "",
    [int]$Limit = 0,
    [switch]$NightOnly,
    [int]$DayStartHour = 7,
    [int]$DayEndHour = 22,
    [switch]$DryRun,
    [switch]$Status,
    [switch]$Stop
)

$ErrorActionPreference = "Continue"
$repo = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
Set-Location $repo
$outDir = Join-Path $repo $OutRoot
$tmpRoot = Join-Path $outDir "_tmp"
New-Item -ItemType Directory -Force $outDir, $tmpRoot | Out-Null
$pidFile = Join-Path $outDir "longread-runner.pid"
$logFile = Join-Path $outDir "longread-runner.log"
$pausedFile = Join-Path $repo "outputs\.paused"
$stoppedFile = Join-Path $repo "outputs\.stopped"
$modeFile = Join-Path $repo "outputs\.bandwidth_mode"
$engineImg = "dformoso/wallaby-engine:2026.12"
$refInContainer = "/work/indexes/hg38-977b85a30d/hg38.analysisSet.noEBV.fa"
$cgiBedIn = "/wallaby/data/annotation/hg38.cpgIslandExt.bed"

function Say($msg) {
    $line = "{0:yyyy-MM-dd HH:mm:ss}  {1}" -f (Get-Date), $msg
    Add-Content -Path $logFile -Value $line
    Write-Host $line
}
function Alive($id) { [bool]($id -and (Get-Process -Id ([int]$id) -ErrorAction SilentlyContinue)) }

if ($Status) {
    $alive = (Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))
    $done = @(Get-ChildItem $outDir -Recurse -Filter "longread.json" -File -ErrorAction SilentlyContinue)
    $rois = @(Get-ChildItem $RoiDir -Filter "*.roi.bam" -File -ErrorAction SilentlyContinue)
    "longread-runner: $(if ($alive) { 'running (pid ' + (Get-Content $pidFile) + ')' } else { 'NOT running' }) | done: $($done.Count) | roi_bams: $($rois.Count)"
    if (Test-Path $logFile) { Get-Content $logFile -Tail 10 }
    return
}
if ($Stop) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))) {
        Stop-Process -Id ([int](Get-Content $pidFile)) -Force
        "stopped longread-runner"
    } else {
        "longread-runner was not running"
    }
    Remove-Item $pidFile -ErrorAction SilentlyContinue
    return
}

$sraMirrors = @(
    "https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}",
    "https://s3.amazonaws.com/sra-pub-run-odp/sra/{0}/{0}",
    "https://sra-pub-run-odp.s3.us-east-1.amazonaws.com/sra/{0}/{0}",
    "https://s3.us-east-1.amazonaws.com/sra-pub-run-odp/sra/{0}/{0}"
)
function Test-S3Available([string]$acc) {
    $u = $sraMirrors[0] -f $acc
    try {
        $req = [System.Net.WebRequest]::Create($u)
        $req.Method = "HEAD"
        $req.Timeout = 10000
        $resp = $req.GetResponse()
        $len = if ([int]$resp.StatusCode -eq 200 -and $resp.ContentLength -gt 0) { [long]$resp.ContentLength } else { 0L }
        $resp.Close()
        return $len
    } catch {
        return 0L
    }
}

$parsePy = @'
import json, pathlib, re, sys
txt = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")
blocks = re.findall(r'(?ms)^\[\[runs\]\].*?(?=^\[\[runs\]\]|\Z)', txt)
items = []
for b in blocks:
    acc = re.search(r'(?m)^accession = "([^"]+)"', b)
    st = re.search(r'(?m)^study = "([^"]+)"', b)
    mod = re.search(r'(?m)^modality = "([^"]+)"', b)
    bm = re.search(r'(?m)^bytes = (\d+)', b)
    fq = re.search(r'(?m)^# fastq_ftp = (.+)$', b)
    sub = re.search(r'(?m)^# submitted_ftp = (.+)$', b)
    if not acc:
        continue
    bams = [u.strip() for u in (sub[1].split(";") if sub else []) if u.strip().lower().endswith((".bam", ".cram"))]
    fqs = [u.strip() for u in (fq[1].split(";") if fq else []) if u.strip()]
    chosen = bams[0] if bams else (fqs[0] if fqs else "")
    url = ("https://" + chosen) if chosen and not chosen.startswith("http") else chosen
    st_s = st[1] if st else ""
    is_bam = bool(bams)
    # Priority: HBV positive controls FIRST (SRR24181842/SRR24181843), then preserve interleaved manifest order
    prio = 0 if st_s == "PRJNA956059" else 1
    items.append({
        "accession": acc[1],
        "study": st_s,
        "modality": mod[1] if mod else "ont",
        "bytes": int(bm[1]) if bm else 0,
        "source_kind": "bam" if is_bam else "fastq",
        "url": url,
        "prio": prio,
        "idx": len(items),
    })
items.sort(key=lambda x: (x["prio"], x["idx"]))
print(json.dumps(items))
'@
$runs = ($parsePy | python3.14 - (Join-Path $repo $Manifest)) | ConvertFrom-Json
if ($Accession) { $runs = @($runs | Where-Object { $_.accession -eq $Accession }) }
if ($Limit -gt 0) { $runs = @($runs | Select-Object -First $Limit) }
function Resolve-RunSource($r) {
    if ($r.source_kind -ne "fastq") { return }
    $s3Len = [long](Test-S3Available $r.accession)
    if ($s3Len -gt 0) {
        $r.source_kind = "sra"
        $r.url = ($sraMirrors[0] -f $r.accession)
        $r.exact_bytes = $s3Len
        if ([long]$r.bytes -le 0) { $r.bytes = $s3Len }
    }
}
foreach ($r in $runs) {
    $r | Add-Member -NotePropertyName exact_bytes -NotePropertyValue 0L -Force
}

if ($DryRun) {
    "Dry-run: $($runs.Count) long-read run(s) from $Manifest"
    foreach ($r in $runs) {
        if (-not (Test-Path (Join-Path $outDir "$($r.accession)\longread.json"))) {
            Resolve-RunSource $r
        }
        $gb = [math]::Round($r.bytes / 1GB, 1)
        "{0,-12} {1,-12} {2,-4} {3,-5} {4,6} GB  {5}" -f $r.accession, $r.study, $r.modality, $r.source_kind, $gb, $r.url
    }
    return
}

if (Test-Path $tmpRoot) { Remove-Item -Recurse -Force $tmpRoot -ErrorAction SilentlyContinue }
New-Item -ItemType Directory -Force $RoiDir | Out-Null
Set-Content -Path $pidFile -Value $PID -Encoding ascii
Say "longread-runner started (pid $PID, runs=$($runs.Count), threads=$Threads, roi=$RoiDir)"
try { & python3.14 (Join-Path $repo "tools\write_addons_status.py") | Out-Null } catch {}

$doneAccs = @($runs | Where-Object { Test-Path (Join-Path $outDir "$($_.accession)\longread.json") } | ForEach-Object { $_.accession })
$scanRunning = [bool]((docker ps -q --filter "name=^/wallaby-longread-scan$" 2>$null) -join '')
if ($doneAccs.Count -gt 0 -or -not $scanRunning) {
    $cleanDonePy = @'
import json, shutil, sys
from pathlib import Path
raw = json.loads(sys.stdin.buffer.read().decode("utf-8-sig"))
accs = set(raw.get("done") or ())
prune_lr = bool(raw.get("prune_lr"))
tmp_root = Path("/work/longread_tmp")
if tmp_root.exists():
    for d in list(tmp_root.iterdir()):
        if not d.is_dir():
            continue
        if d.name in accs or (prune_lr and d.name.startswith("wallaby-lr-")):
            shutil.rmtree(d, ignore_errors=True)
'@
    $b64 = [Convert]::ToBase64String([Text.Encoding]::UTF8.GetBytes($cleanDonePy))
    (@{ done = $doneAccs; prune_lr = (-not $scanRunning) } | ConvertTo-Json -Compress) | docker run --rm -i -v "wallaby_scratch:/work" --entrypoint python3 $engineImg -c "import base64; exec(base64.b64decode('$b64'))" 2>$null | Out-Null
}
$repoMount = "${repo}:/wallaby"
$workMount = "wallaby_scratch:/work"
$roiMount = "${RoiDir}:/roi"
$outRel = $OutRoot.Replace("\", "/")
$dlName = "wallaby-longread-dl"
$scanName = "wallaby-longread-scan"

function Is-FullBandwidth247 {
    if (-not (Test-Path $modeFile)) { return $false }
    try { return ((Get-Content -Path $modeFile -Raw -ErrorAction Stop).Trim().ToLower() -eq "full_24_7") } catch { return $false }
}
function Is-DayWindow {
    if (Is-FullBandwidth247) { return $false }
    $h = (Get-Date).Hour
    if ($DayStartHour -lt $DayEndHour) { return ($h -ge $DayStartHour) -and ($h -lt $DayEndHour) }
    return ($h -ge $DayStartHour) -or ($h -lt $DayEndHour)
}
function Wait-IfPaused {
    $logged = $false
    while ((Test-Path $pausedFile) -and -not (Test-Path $stoppedFile)) {
        if (-not $logged) { Say "Paused (outputs/.paused): waiting quietly"; $logged = $true }
        Start-Sleep -Seconds 10
    }
    if ($logged -and -not (Test-Path $stoppedFile)) { Say "Resumed (outputs/.paused removed)" }
}
function Wait-ForDisk([double]$minFreeGB = 150) {
    $announced = $false
    while (-not (Test-Path $stoppedFile)) {
        if ($null -ne $script:activeScan -and $script:activeScan.proc.HasExited) {
            Complete-ActiveScan
        }
        $freeGB = (Get-PSDrive C).Free / 1GB
        if ($freeGB -ge $minFreeGB) { return }
        if (-not $announced) {
            Say ("Low disk on C: ({0:N1} GB free < {1:N0} GB): waiting before starting download" -f $freeGB, $minFreeGB)
            $announced = $true
        }
        Start-Sleep -Seconds 60
        Wait-IfPaused
    }
}
function Wait-ForNight {
    Wait-IfPaused
    if (Test-Path $stoppedFile) { return }
    if (-not $NightOnly) { return }
    $announced = $false
    while ((Is-DayWindow) -and -not (Test-Path $stoppedFile)) {
        if ($null -ne $script:activeScan -and $script:activeScan.proc.HasExited) {
            Complete-ActiveScan
        }
        Wait-IfPaused
        if (Test-Path $stoppedFile) { return }
        if (-not (Is-DayWindow)) { break }
        if (-not $announced) {
            Say ("Daytime window ({0:D2}:00-{1:D2}:00): sleeping until {1:D2}:00 so total pipeline download stays <= 50 Mbps" -f $DayStartHour, $DayEndHour)
            $announced = $true
        }
        Start-Sleep -Seconds 30
    }
}

function Parse-DockerMemGiB([string]$memUsage) {
    if (-not $memUsage) { return 0.0 }
    $used = ($memUsage -split '/')[0].Trim()
    if ($used -match '^([0-9]+(?:\.[0-9]+)?)\s*(GiB|GB|MiB|MB|KiB|KB|B)$') {
        $val = [double]$Matches[1]
        switch ($Matches[2]) {
            "GiB" { return $val }
            "GB"  { return $val * 1e9 / 1073741824.0 }
            "MiB" { return $val / 1024.0 }
            "MB"  { return $val * 1e6 / 1073741824.0 }
            "KiB" { return $val / 1048576.0 }
            "KB"  { return $val * 1e3 / 1073741824.0 }
            "B"   { return $val / 1073741824.0 }
        }
    }
    return 0.0
}
function Get-EngineRssGiB {
    $names = @(docker ps --filter "name=^/wallaby-engine-run" --format "{{.Names}}" 2>$null | Where-Object { $_ -and $_.Trim() })
    if ($names.Count -eq 0) { return 0.0 }
    $lines = @(docker stats --no-stream --format "{{.MemUsage}}" @names 2>$null)
    $tot = 0.0
    foreach ($ln in $lines) { $tot += (Parse-DockerMemGiB $ln) }
    return $tot
}
function Wait-EngineRamSafe([double]$maxEngineGiB = 22.0) {
    $announced = $false
    while (-not (Test-Path $stoppedFile)) {
        Wait-IfPaused
        if (Test-Path $stoppedFile) { return $false }
        $rss = Get-EngineRssGiB
        if ($rss -lt $maxEngineGiB) {
            if ($announced) {
                Say ("Engine RSS dropped to {0:N1} GiB (< {1:N0} GiB): resuming longread-scan launch" -f $rss, $maxEngineGiB)
            }
            return $true
        }
        if (-not $announced) {
            Say ("WSL2 RAM gate: wallaby-engine-run RSS is {0:N1} GiB (>= {1:N0} GiB); waiting 30s before launching longread-scan" -f $rss, $maxEngineGiB)
            $announced = $true
        }
        Start-Sleep -Seconds 30
    }
    return $false
}

$script:activeScan = $null
function Complete-ActiveScan([switch]$StopNow) {
    $st = $script:activeScan
    if ($null -eq $st) { return }
    $proc = $st.proc
    $sAcc = $st.acc
    $sName = $st.scanName
    $sDoneJson = $st.doneJson
    $sDlDir = $st.dlDir
    $sLog = $st.scanLog
    $sErr = $st.scanErrLog
    $stoppedScan = $false
    if ($StopNow -and -not $proc.HasExited) {
        docker stop -t 15 $sName 2>$null | Out-Null
        $proc.WaitForExit(20000) | Out-Null
        $stoppedScan = $true
        Say "[$sAcc] stopped longread-scan ($sName); keeping $sDlDir for retry"
    }
    while (-not $proc.HasExited) {
        Start-Sleep -Seconds 10
        if ((Test-Path $stoppedFile) -and -not $proc.HasExited) {
            docker stop -t 15 $sName 2>$null | Out-Null
            $proc.WaitForExit(20000) | Out-Null
            $stoppedScan = $true
            Say "[$sAcc] stopped longread-scan (outputs/.stopped); keeping $sDlDir for retry"
            break
        }
    }
    $scanDone = $false
    if (-not $stoppedScan) {
        $proc.WaitForExit()
        $proc.Refresh()
        $scanRc = $proc.ExitCode
        if ($scanRc -eq 0 -and (Test-Path $sDoneJson)) {
            $scanDone = $true
            Say "[$sAcc] DONE -> $sDoneJson"
        } else {
            $tailParts = @()
            if (Test-Path $sLog) { $tailParts += (Get-Content $sLog -Tail 3 -ErrorAction SilentlyContinue) }
            if (Test-Path $sErr) { $tailParts += (Get-Content $sErr -Tail 3 -ErrorAction SilentlyContinue) }
            $scanTail = ($tailParts | Where-Object { $_ }) -join " | "
            Say "[$sAcc] WARN longread-scan exit $scanRc; keeping $sDlDir for retry | $scanTail"
        }
    }
    docker rm -f $sName 2>$null | Out-Null
    if ($scanDone) {
        docker run --rm -v $workMount --entrypoint sh $engineImg -c "rm -rf '$sDlDir'" 2>$null | Out-Null
    }
    $script:activeScan = $null
    try { & python3.14 (Join-Path $repo "tools\write_addons_status.py") | Out-Null } catch {}
}

try {
foreach ($r in $runs) {
    if (Test-Path $stoppedFile) { Say "Stopped flag (outputs/.stopped) present: exiting"; break }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { Say "Stopped flag (outputs/.stopped) present: exiting"; break }
    if ($null -ne $script:activeScan -and $script:activeScan.proc.HasExited) {
        Complete-ActiveScan
    }
    $acc = $r.accession
    $sdir = Join-Path $outDir $acc
    $doneJson = Join-Path $sdir "longread.json"
    if (Test-Path $doneJson) { continue }
    Resolve-RunSource $r
    if (-not $r.url) { Say "[$acc] SKIP no URL"; continue }
    Wait-ForNight
    if (Test-Path $stoppedFile) { Say "Stopped flag (outputs/.stopped) present: exiting"; break }
    New-Item -ItemType Directory -Force $sdir | Out-Null
    $leaf = if ($r.source_kind -eq "sra") { "$acc.sra" } else { ($r.url -split "/")[-1] }
    $dlDir = "/work/longread_tmp/$acc"
    $dlIn = "$dlDir/$leaf"
    $outIn = "/wallaby/$outRel/$acc/longread.json"
    $roiPath = "/roi/$acc.roi.bam"

    try {
        $minReuseBytes = if ([long]$r.bytes -gt 0) { [long][math]::Max([long]1048576, [long][math]::Floor([double]$r.bytes * 0.5)) } else { [long]1048576 }
        $exactBytes = [long]$r.exact_bytes
        $statRaw = (docker run --rm -v $workMount --entrypoint sh $engineImg -c "if [ -f '$dlIn' ] && [ ! -f '${dlIn}.aria2' ]; then stat -c '%s %b' '$dlIn'; else echo '0 0'; fi" 2>$null | Select-Object -First 1)
        $existingSize = 0L
        $existingBlocks = 0L
        if ($statRaw) {
            $statParts = ($statRaw -split '\s+')
            if ($statParts.Count -ge 2) {
                [void][long]::TryParse($statParts[0], [ref]$existingSize)
                [void][long]::TryParse($statParts[1], [ref]$existingBlocks)
            }
        }
        $allocBytes = $existingBlocks * 512L
        $nonSparse = ($existingSize -gt 0) -and ($allocBytes -ge [long][math]::Floor([double]$existingSize * 0.99))
        $sizeOk = if ($exactBytes -gt 0) { $existingSize -eq $exactBytes } else { $existingSize -ge $minReuseBytes }
        $dlFailed = $false
        if ($sizeOk -and $nonSparse) {
            Say ("[$acc] reusing completed download $dlIn ({0:N2} GB, no .aria2)" -f ($existingSize / 1GB))
        } else {
            if ($existingSize -gt 0 -and -not $nonSparse) {
                Say ("[$acc] removing sparse partial $dlIn ({0:N2} GB alloc / {1:N2} GB apparent)" -f ($allocBytes / 1GB), ($existingSize / 1GB))
                docker run --rm -v $workMount --entrypoint sh $engineImg -c "rm -f '$dlIn'" 2>$null | Out-Null
            }
        while ($true) {
            if ($null -ne $script:activeScan -and $script:activeScan.proc.HasExited) {
                Complete-ActiveScan
            }
            Wait-ForNight
            if (Test-Path $stoppedFile) { $dlFailed = $true; break }
            Wait-ForDisk 150
            if (Test-Path $stoppedFile) { $dlFailed = $true; break }
            docker rm -f $dlName 2>$null | Out-Null
            if ($r.source_kind -eq "sra") {
                $urls = @($sraMirrors | ForEach-Object { $_ -f $acc })
                $ariaArgs = @("-x", "16", "-s", "32", "-k", "8M", "--file-allocation=none", "--auto-file-renaming=false", "--allow-overwrite=true", "--continue=true", "--max-tries=0", "--retry-wait=10", "--timeout=60", "--connect-timeout=30", "--console-log-level=warn", "--summary-interval=30", "-d", $dlDir, "-o", $leaf) + $urls
            } else {
                $ariaArgs = @("-x", "16", "-s", "16", "-k", "8M", "--file-allocation=none", "--auto-file-renaming=false", "--allow-overwrite=true", "--continue=true", "--max-tries=0", "--retry-wait=10", "--timeout=60", "--connect-timeout=30", "--console-log-level=warn", "--summary-interval=30", "-d", $dlDir, "-o", $leaf, $r.url)
            }
            Say "[$acc] downloading $($r.source_kind) ($([math]::Round($r.bytes/1GB,1)) GB) via aria2c -> $dlIn"
            $dlLog = Join-Path $sdir "download.log"
            $dlArgs = @("run", "--rm", "--name", $dlName, "-v", $workMount, "--entrypoint", "aria2c", $engineImg) + $ariaArgs
            $dlProc = Start-Process -FilePath "docker" -NoNewWindow -PassThru -RedirectStandardOutput $dlLog -RedirectStandardError (Join-Path $sdir "download.err.log") -ArgumentList $dlArgs
            $null = $dlProc.Handle
            $pausedForDay = $false
            $stoppedRun = $false
            while (-not $dlProc.HasExited) {
                Start-Sleep -Seconds 10
                if ($null -ne $script:activeScan -and $script:activeScan.proc.HasExited) {
                    Complete-ActiveScan
                }
                if ((Test-Path $stoppedFile) -and -not $dlProc.HasExited) {
                    docker stop -t 15 $dlName 2>$null | Out-Null
                    $dlProc.WaitForExit(20000) | Out-Null
                    $stoppedRun = $true
                    Say "[$acc] stopped aria2c (outputs/.stopped); partial kept in $dlDir"
                    break
                }
                if ((Test-Path $pausedFile) -and -not $dlProc.HasExited) {
                    docker stop -t 15 $dlName 2>$null | Out-Null
                    $dlProc.WaitForExit(20000) | Out-Null
                    $pausedForDay = $true
                    Say "[$acc] paused aria2c (outputs/.paused); partial kept in $dlDir"
                    break
                }
                $freeGB = (Get-PSDrive C).Free / 1GB
                if ($freeGB -lt 100 -and -not $dlProc.HasExited) {
                    docker stop -t 15 $dlName 2>$null | Out-Null
                    $dlProc.WaitForExit(20000) | Out-Null
                    $pausedForDay = $true
                    Say ("[$acc] paused aria2c (C: only {0:N1} GB free < 100 GB); partial kept in $dlDir" -f $freeGB)
                    break
                }
                if ($NightOnly -and (Is-DayWindow) -and -not $dlProc.HasExited) {
                    docker stop -t 15 $dlName 2>$null | Out-Null
                    $dlProc.WaitForExit(20000) | Out-Null
                    $pausedForDay = $true
                    Say "[$acc] paused aria2c at daytime window (${DayStartHour}:00); partial kept in $dlDir for resume at ${DayEndHour}:00"
                    break
                }
            }
            if ($stoppedRun) { $dlFailed = $true; break }
            if ($pausedForDay) { continue }
            $dlProc.WaitForExit()
            $dlProc.Refresh()
            $exitCode = $dlProc.ExitCode
            if ($null -eq $exitCode -and (Test-Path $dlLog) -and ((Get-Content $dlLog -Tail 20 -ErrorAction SilentlyContinue) -join "`n") -match '\(OK\):download completed\.') {
                $exitCode = 0
            }
            if ($exitCode -ne 0) {
                $tail = if (Test-Path $dlLog) { (Get-Content $dlLog -Tail 5 -ErrorAction SilentlyContinue) -join " | " } else { "" }
                Say "[$acc] WARN aria2c failed (exit $exitCode); partial kept in $dlDir | $tail"
                $dlFailed = $true
            } else {
                $dlFailed = $false
            }
            break
        }
        }
        if (Test-Path $stoppedFile) { break }
        if ($dlFailed) { continue }
        # Wait for prior background scan (N-1) before starting scan (N)
        if ($null -ne $script:activeScan) {
            Say ("[$acc] download ready; waiting for active scan {0} to finish before launching scan" -f $script:activeScan.acc)
            Complete-ActiveScan
        }
        Wait-IfPaused
        if (Test-Path $stoppedFile) { break }
        if (-not (Wait-EngineRamSafe 22.0)) { break }
        $mmFlag = if (Test-Path (Join-Path $repo "data\mmseqs2_db\wallaby_nt_v2.dbtype")) { @("--mmseqs-db", "/wallaby/data/mmseqs2_db/wallaby_nt_v2") } else { @() }
        docker rm -f $scanName 2>$null | Out-Null
        $scanLog = Join-Path $sdir "scan.log"
        $scanErrLog = Join-Path $sdir "scan.err.log"
        Say "[$acc] launching background wallaby longread-scan (platform=$($r.modality), threads=$Threads, mem=16g) -> $scanLog"
        $scanArgs = @(
            "run", "--rm", "--name", $scanName, "--cpus=$Threads", "--memory=16g",
            "-e", "PYTHONPATH=/wallaby", "-e", "TMPDIR=/work/longread_tmp",
            "-v", $repoMount, "-v", $workMount, "-v", $roiMount, "-w", "/wallaby",
            "--entrypoint", "python3", $engineImg,
            "-m", "wallaby", "longread-scan", "--input", $dlIn, "--align", "--platform", $r.modality,
            "--recipient", $refInContainer, "--cpg-islands", $cgiBedIn,
            "--roi-bam", $roiPath, "--sample", $acc, "--threads", "$Threads"
        ) + $mmFlag + @("--out", $outIn)
        $scanProc = Start-Process -FilePath "docker" -NoNewWindow -PassThru -RedirectStandardOutput $scanLog -RedirectStandardError $scanErrLog -ArgumentList $scanArgs
        $null = $scanProc.Handle
        $script:activeScan = @{
            proc       = $scanProc
            acc        = $acc
            doneJson   = $doneJson
            dlDir      = $dlDir
            scanName   = $scanName
            scanLog    = $scanLog
            scanErrLog = $scanErrLog
            outIn      = $outIn
            roiPath    = $roiPath
        }
    } catch {
        Say "[$acc] ERROR $($_.Exception.Message)"
        continue
    } finally {
        docker rm -f $dlName 2>$null | Out-Null
    }
}
} finally {
    if ($null -ne $script:activeScan) {
        Complete-ActiveScan -StopNow:(Test-Path $stoppedFile)
    }
    Remove-Item $pidFile -ErrorAction SilentlyContinue
    Say "longread-runner finished"
}
