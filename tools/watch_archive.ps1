param(
    [string]$ArchiveDir = "D:\wallaby_archive",
    [string]$OutRoot = "outputs\lgt_ageing",
    [string]$LongreadRoot = "outputs\lgt_longread",
    [int]$Threads = 4,
    [int]$PollSeconds = 120,
    [int]$SyncSeconds = 600,
    [switch]$Watch,
    [switch]$Status,
    [switch]$Stop
)

$ErrorActionPreference = "Continue"
$repo = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
Set-Location $repo
$addonsDir = Join-Path $repo (Join-Path $OutRoot "addons")
New-Item -ItemType Directory -Force $addonsDir | Out-Null
$pidFile = Join-Path $addonsDir "watch-archive.pid"
$logFile = Join-Path $addonsDir "watch-archive.log"
$pausedFile = Join-Path $repo "outputs\.paused"
$stoppedFile = Join-Path $repo "outputs\.stopped"
$engineImg = "dformoso/wallaby-engine:2026.12"
$refInContainer = "/work/indexes/hg38-977b85a30d/hg38.analysisSet.noEBV.fa"
$sentIndex = if (Test-Path (Join-Path $repo "data\ref_genomes\sentinel_v2\sentinel_index.json")) { "/wallaby/data/ref_genomes/sentinel_v2/sentinel_index.json" } else { "/wallaby/data/ref_genomes/sentinel/sentinel_index.json" }
$v4Addon = "/wallaby/data/ref_genomes/screen_v4_addon/donors.fa"
$mmseqsDb = if (Test-Path (Join-Path $repo "data\mmseqs2_db\wallaby_nt_v2.dbtype")) { Join-Path $repo "data\mmseqs2_db\wallaby_nt_v2" } else { Join-Path $repo "data\mmseqs2_db\wallaby_nt" }
$cohortPlanIn = "/wallaby/datasets/lgt_ageing_plan.json"
$hasCohortPlan = Test-Path (Join-Path $repo "datasets\lgt_ageing_plan.json")
$usesV5 = Test-Path (Join-Path $repo "data\ref_genomes\screen_v5\donors.fa")
$outRootRel = $OutRoot.Replace("\", "/")
$lrRootRel = $LongreadRoot.Replace("\", "/")

function Say($msg) {
    $line = "{0:yyyy-MM-dd HH:mm:ss}  {1}" -f (Get-Date), $msg
    Add-Content -Path $logFile -Value $line
    Write-Host $line
}
function Alive($id) { [bool]($id -and (Get-Process -Id ([int]$id) -ErrorAction SilentlyContinue)) }
function Wait-IfPaused {
    $logged = $false
    while ((Test-Path $pausedFile) -and -not (Test-Path $stoppedFile)) {
        if (-not $logged) { Say "paused (outputs/.paused): waiting quietly"; $logged = $true }
        Start-Sleep -Seconds 10
    }
    if ($logged -and -not (Test-Path $stoppedFile)) { Say "resumed (outputs/.paused removed)" }
}

if ($Status) {
    $alive = (Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))
    $crams = @(Get-ChildItem $ArchiveDir -Filter "*.wra.cram" -File -ErrorAction SilentlyContinue)
    $done = @(Get-ChildItem $addonsDir -Recurse -Filter "done.json" -File -ErrorAction SilentlyContinue)
    "watch-archive: $(if ($alive) { 'running (pid ' + (Get-Content $pidFile) + ')' } else { 'NOT running' }) | archives: $($crams.Count) | screened: $($done.Count)"
    if (Test-Path $logFile) { Get-Content $logFile -Tail 10 }
    return
}
if ($Stop) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))) {
        Stop-Process -Id ([int](Get-Content $pidFile)) -Force
        "stopped watch-archive"
    } else {
        "watch-archive was not running"
    }
    Remove-Item $pidFile -ErrorAction SilentlyContinue
    return
}

if ($Watch) {
    if ((Test-Path $pidFile) -and (Alive (Get-Content $pidFile -ErrorAction SilentlyContinue))) {
        "watch-archive already running, pid " + (Get-Content $pidFile)
        return
    }
    Set-Content -Path $pidFile -Value $PID -Encoding ascii
    Say "watch-archive started (pid $PID, archive=$ArchiveDir, threads=$Threads, poll=${PollSeconds}s, sync=${SyncSeconds}s)"
}

$repoMount = "${repo}:/wallaby"
$archMount = "${ArchiveDir}:/archive:ro"
$workMount = "wallaby_scratch:/work:ro"

function Process-OneSample($cramFile) {
    $sample = $cramFile.Name -replace "\.wra\.cram$", ""
    $sidecar = Join-Path $ArchiveDir "$sample.wra.json"
    if (-not (Test-Path $sidecar)) { return $false }
    $sdir = Join-Path $addonsDir $sample
    $doneFile = Join-Path $sdir "done.json"
    if (Test-Path $doneFile) { return $false }
    New-Item -ItemType Directory -Force $sdir | Out-Null
    $cramIn = "/archive/$($cramFile.Name)"
    $sdirIn = "/wallaby/$outRootRel/addons/$sample"

    $sentOut = Join-Path $sdir "sentinel.json"
    if (-not (Test-Path $sentOut)) {
        Say "[$sample] 1/4 sentinel-scan"
        docker run --rm --name "wallaby-archive-sentinel-$PID" --cpus=$Threads --memory=8g -e PYTHONPATH=/wallaby `
            -v $repoMount -v $archMount -v $workMount -w /wallaby `
            --entrypoint python3 $engineImg `
            -m wallaby sentinel-scan --input $cramIn --reference $refInContainer `
            --index $sentIndex --sample $sample --out "$sdirIn/sentinel.json"
        if ($LASTEXITCODE -ne 0) { Say "[$sample] WARN sentinel-scan exit $LASTEXITCODE"; return $false }
    } else { Say "[$sample] 1/4 sentinel-scan (cached)" }

    if (Test-Path $stoppedFile) { return $false }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { return $false }

    $dnOut = Join-Path $sdir "denovo.json"
    $contigsPath = Join-Path $sdir "contigs.fa"
    if (-not (Test-Path $dnOut)) {
        Say "[$sample] 2/4 denovo-scan"
        docker run --rm --name "wallaby-archive-denovo-$PID" --cpus=$Threads --memory=16g -e PYTHONPATH=/wallaby `
            -v $repoMount -v $archMount -v $workMount -w /wallaby `
            --entrypoint python3 $engineImg `
            -m wallaby denovo-scan --input $cramIn --reference $refInContainer `
            --sample $sample --out "$sdirIn/denovo.json" --contigs-fa "$sdirIn/contigs.fa"
        if ($LASTEXITCODE -ne 0) { Say "[$sample] WARN denovo-scan exit $LASTEXITCODE"; return $false }
    } else { Say "[$sample] 2/4 denovo-scan (cached)" }

    if (Test-Path $stoppedFile) { return $false }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { return $false }

    $mmseqsOut = Join-Path $sdir "mmseqs.tsv"
    if ((Test-Path $mmseqsOut) -and (Get-Item $mmseqsOut).Length -gt 0) {
        Say "[$sample] 3/4 mmseqs2 (cached)"
    } elseif ((Test-Path $contigsPath) -and (Get-Item $contigsPath).Length -gt 0 -and (Test-Path "$mmseqsDb.dbtype")) {
        Say "[$sample] 3/4 mmseqs2 easy-search"
        & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $repo "tools\run_mmseqs2.ps1") `
            -QueryFasta $contigsPath -TargetDb $mmseqsDb -OutTsv $mmseqsOut -Threads $Threads
        if ($LASTEXITCODE -ne 0) { Say "[$sample] WARN mmseqs2 exit $LASTEXITCODE" }
    } else {
        Say "[$sample] 3/4 mmseqs2 skipped (no contigs or DB)"
    }

    if (Test-Path $stoppedFile) { return $false }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { return $false }

    $rsOut = Join-Path $sdir "rescan_v4.json"
    if ($usesV5 -and $OutRoot -like "*lgt_ageing*") {
        Say "[$sample] 4/4 rescan-archive skipped (screen_v5 already includes phages/ICEs/TEs)"
    } elseif (Test-Path $rsOut) {
        Say "[$sample] 4/4 rescan-archive (cached)"
    } elseif (Test-Path (Join-Path $repo "data\ref_genomes\screen_v4_addon\donors.fa.bwt")) {
        Say "[$sample] 4/4 rescan-archive (screen_v4_addon, donor-first)"
        docker run --rm --name "wallaby-archive-rescan-$PID" --cpus=$Threads --memory=16g -e PYTHONPATH=/wallaby `
            -v $repoMount -v $archMount -v $workMount -w /wallaby `
            --entrypoint python3 $engineImg `
            -m wallaby rescan-archive --cram $cramIn --reference $refInContainer `
            --addon-donor $v4Addon --sample $sample --threads $Threads --out "$sdirIn/rescan_v4.json"
        if ($LASTEXITCODE -ne 0) { Say "[$sample] WARN rescan-archive exit $LASTEXITCODE"; return $false }
    } else {
        Say "[$sample] 4/4 rescan-archive skipped (screen_v4_addon index missing)"
    }

    $stamp = @{ sample = $sample; completed = (Get-Date -Format o); cram = $cramFile.Name } | ConvertTo-Json -Compress
    $tmpDone = "$doneFile.tmp"
    Set-Content -Path $tmpDone -Value $stamp -Encoding utf8
    Move-Item -Force $tmpDone $doneFile
    Say "[$sample] DONE"
    return $true
}

function Rebuild-Enriched {
    $resPath = Join-Path $repo (Join-Path $OutRoot "out\results.json")
    if (-not (Test-Path $resPath)) { Say "rerank skipped: $resPath missing"; return }
    $mergeOut = & python3.14 (Join-Path $repo "tools\merge_addon_sidecars.py") --out-root $OutRoot --longread-root $LongreadRoot
    Say ("merged sidecars: " + (($mergeOut -join " ") -replace "\s+", " "))
    $lrFlag = @()
    $lrMerged = Join-Path $addonsDir "merged_longread.json"
    if ((Test-Path $lrMerged) -and ((Get-Content $lrMerged -Raw) -match ':\s*\{')) {
        $lrFlag = @("--longread", "/wallaby/$outRootRel/addons/merged_longread.json")
    }
    $planFlag = if ($hasCohortPlan -and $OutRoot -like "*lgt_ageing*") { @("--cohort-plan", $cohortPlanIn) } else { @() }
    if (Test-Path $stoppedFile) { return }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { return }
    Say "running wallaby rerank -> out_enriched/index.html"
    docker run --rm --name "wallaby-archive-rerank-$PID" --cpus=$Threads --memory=8g -e PYTHONPATH=/wallaby `
        -v $repoMount -v $archMount -w /wallaby `
        --entrypoint python3 $engineImg `
        -m wallaby rerank "/wallaby/$outRootRel/out/results.json" `
        --sentinel "/wallaby/$outRootRel/addons/merged_sentinel.json" `
        --denovo "/wallaby/$outRootRel/addons/merged_extra_loci.json" `
        --archive-dir /archive `
        @lrFlag @planFlag `
        --out "/wallaby/$outRootRel/out_enriched"
    if ($LASTEXITCODE -eq 0) {
        Say "updated $OutRoot/out_enriched/index.html"
    } else {
        Say "WARN rerank exit $LASTEXITCODE"
    }
    try { & python3.14 (Join-Path $repo "tools\write_addons_status.py") | Out-Null } catch {}
}

$firstPass = $true
while ($true) {
    if (Test-Path $stoppedFile) { Say "stopped flag (outputs/.stopped) present: exiting"; break }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { Say "stopped flag (outputs/.stopped) present: exiting"; break }
    $crams = @(Get-ChildItem $ArchiveDir -Filter "*.wra.cram" -File -ErrorAction SilentlyContinue | Sort-Object Name)
    $didAny = $false
    foreach ($cram in $crams) {
        if (Test-Path $stoppedFile) { break }
        Wait-IfPaused
        if (Test-Path $stoppedFile) { break }
        if (Process-OneSample $cram) { $didAny = $true }
    }
    if (Test-Path $stoppedFile) { Say "stopped flag (outputs/.stopped) present: exiting"; break }
    Wait-IfPaused
    if (Test-Path $stoppedFile) { Say "stopped flag (outputs/.stopped) present: exiting"; break }
    $enrichedIndex = Join-Path $repo (Join-Path $OutRoot "out_enriched\index.html")
    $srcRes = Join-Path $repo (Join-Path $OutRoot "out\results.json")
    $dstRes = Join-Path $repo (Join-Path $OutRoot "out_enriched\results.json")
    $stale = $false
    $ageSec = 0
    if (Test-Path $srcRes) {
        if (-not (Test-Path $dstRes)) {
            $stale = $true
        } else {
            $ageSec = ((Get-Item $srcRes).LastWriteTimeUtc - (Get-Item $dstRes).LastWriteTimeUtc).TotalSeconds
            if ($ageSec -ge $SyncSeconds) { $stale = $true }
        }
    }
    if ($didAny -or $stale -or ($firstPass -and -not (Test-Path $enrichedIndex))) {
        if ($stale -and -not $didAny) { Say ("out/results.json is {0:N0}s newer than out_enriched -> syncing" -f $ageSec) }
        Rebuild-Enriched
    } else {
        try { & python3.14 (Join-Path $repo "tools\write_addons_status.py") | Out-Null } catch {}
    }
    $firstPass = $false
    if (-not $Watch) { break }
    $slept = 0
    while ($slept -lt $PollSeconds) {
        if (Test-Path $stoppedFile) { break }
        Start-Sleep -Seconds ([math]::Min(10, $PollSeconds - $slept))
        $slept += 10
    }
}
Remove-Item $pidFile -ErrorAction SilentlyContinue
