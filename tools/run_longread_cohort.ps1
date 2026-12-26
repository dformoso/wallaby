param(
    [string]$Manifest = "datasets\addons\addon_longread.toml",
    [string]$OutRoot = "outputs\longread_addon",
    [string]$RoiDir = "D:\wallaby_archive\longread_roi",
    [int]$Threads = 4,
    [string]$Accession = "",
    [int]$Limit = 0,
    [switch]$NightOnly,
    [int]$DayStartHour = 7,
    [int]$DayEndHour = 23,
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

# Parse [[runs]] + ENA FTP comments via Python for exact ordering & HTTPS resolution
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
    # Priority: HBV gastric positive controls, then native-BAM ONT, then compact HiFi/ONT
    prio = 0 if st_s == "PRJNA956059" else (1 if is_bam and st_s == "PRJEB83979" else (2 if is_bam else 3))
    items.append({
        "accession": acc[1],
        "study": st_s,
        "modality": mod[1] if mod else "ont",
        "bytes": int(bm[1]) if bm else 0,
        "source_kind": "bam" if is_bam else "fastq",
        "url": url,
        "prio": prio,
    })
items.sort(key=lambda x: (x["prio"], x["bytes"], x["accession"]))
print(json.dumps(items))
'@
$runs = ($parsePy | python3.14 - (Join-Path $repo $Manifest)) | ConvertFrom-Json
if ($Accession) { $runs = @($runs | Where-Object { $_.accession -eq $Accession }) }
if ($Limit -gt 0) { $runs = @($runs | Select-Object -First $Limit) }

if ($DryRun) {
    "Dry-run: $($runs.Count) long-read run(s) from $Manifest"
    foreach ($r in $runs) {
        $gb = [math]::Round($r.bytes / 1GB, 1)
        "{0,-12} {1,-12} {2,-4} {3,-5} {4,6} GB  {5}" -f $r.accession, $r.study, $r.modality, $r.source_kind, $gb, $r.url
    }
    return
}

New-Item -ItemType Directory -Force $RoiDir | Out-Null
Set-Content -Path $pidFile -Value $PID -Encoding ascii
Say "longread-runner started (pid $PID, runs=$($runs.Count), threads=$Threads, roi=$RoiDir)"

$repoMount = "${repo}:/wallaby"
$workMount = "wallaby_scratch:/work:ro"
$roiMount = "${RoiDir}:/roi"
$outRel = $OutRoot.Replace("\", "/")

function Is-DayWindow {
    $h = (Get-Date).Hour
    if ($DayStartHour -lt $DayEndHour) { return ($h -ge $DayStartHour) -and ($h -lt $DayEndHour) }
    return ($h -ge $DayStartHour) -or ($h -lt $DayEndHour)
}
function Wait-ForNight {
    if (-not $NightOnly) { return }
    $announced = $false
    while (Is-DayWindow) {
        if (-not $announced) {
            Say ("Daytime window ({0:D2}:00-{1:D2}:00): sleeping until {1:D2}:00 so total pipeline download stays <= 50 Mbps" -f $DayStartHour, $DayEndHour)
            $announced = $true
        }
        Start-Sleep -Seconds 60
    }
}

foreach ($r in $runs) {
    $acc = $r.accession
    $sdir = Join-Path $outDir $acc
    $doneJson = Join-Path $sdir "longread.json"
    if (Test-Path $doneJson) { continue }
    if (-not $r.url) { Say "[$acc] SKIP no URL"; continue }
    Wait-ForNight
    New-Item -ItemType Directory -Force $sdir | Out-Null
    $workTmp = Join-Path $tmpRoot $acc
    New-Item -ItemType Directory -Force $workTmp | Out-Null
    $leaf = ($r.url -split "/")[-1]
    $dlPath = Join-Path $workTmp $leaf
    $dlIn = "/wallaby/$outRel/_tmp/$acc/$leaf"
    $outIn = "/wallaby/$outRel/$acc/longread.json"
    $keepPartial = $false

    try {
        while ($true) {
            Wait-ForNight
            Say "[$acc] downloading $($r.source_kind) ($([math]::Round($r.bytes/1GB,1)) GB) from $($r.url)"
            $curlProc = Start-Process -FilePath "curl.exe" -NoNewWindow -PassThru -ArgumentList @("-fSL", "-C", "-", "--retry", "5", "--retry-delay", "5", "-o", $dlPath, $r.url)
            $pausedForDay = $false
            while (-not $curlProc.HasExited) {
                Start-Sleep -Seconds 30
                if ($NightOnly -and (Is-DayWindow) -and -not $curlProc.HasExited) {
                    Stop-Process -Id $curlProc.Id -Force -ErrorAction SilentlyContinue
                    $pausedForDay = $true
                    $keepPartial = $true
                    Say "[$acc] paused download at daytime window (${DayStartHour}:00); partial kept for resume at ${DayEndHour}:00"
                    break
                }
            }
            if ($pausedForDay) { continue }
            $keepPartial = $false
            if ($curlProc.ExitCode -ne 0 -or -not (Test-Path $dlPath)) {
                Say "[$acc] WARN download failed (exit $($curlProc.ExitCode))"
                $dlFailed = $true
            } else {
                $dlFailed = $false
            }
            break
        }
        if ($dlFailed) { continue }
        Say "[$acc] running wallaby longread-scan (platform=$($r.modality), threads=$Threads)"
        docker run --rm --cpus=$Threads --memory=20g -e PYTHONPATH=/wallaby `
            -v $repoMount -v $workMount -v $roiMount -w /wallaby `
            --entrypoint python3 $engineImg `
            -m wallaby longread-scan --input $dlIn --align --platform $r.modality `
            --recipient $refInContainer --cpg-islands $cgiBedIn `
            --roi-bam "/roi/$acc.roi.bam" --sample $acc --threads $Threads `
            --out $outIn
        if ($LASTEXITCODE -eq 0 -and (Test-Path $doneJson)) {
            Say "[$acc] DONE -> $doneJson"
        } else {
            Say "[$acc] WARN longread-scan exit $LASTEXITCODE"
        }
    } finally {
        # Always remove huge raw long-read download once finished (keep partial only when paused for daytime resume)
        if (-not $keepPartial -and (Test-Path $workTmp)) { Remove-Item -Recurse -Force $workTmp -ErrorAction SilentlyContinue }
    }
}

Remove-Item $pidFile -ErrorAction SilentlyContinue
Say "longread-runner finished"
