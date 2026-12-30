param(
    [Parameter(Mandatory=$true)][string]$QueryFasta,
    [Parameter(Mandatory=$true)][string]$TargetDb,
    [Parameter(Mandatory=$true)][string]$OutTsv,
    [int]$Threads = 16,
    [string]$SplitMemory = "12G",
    [string]$Image = "wallaby-mmseqs2:local"
)

$ErrorActionPreference = "Stop"

if (-not (Test-Path -LiteralPath $QueryFasta)) {
    throw "Query FASTA not found: $QueryFasta"
}
$sizeBytes = (Get-Item -LiteralPath $QueryFasta).Length
if ($sizeBytes -gt 524288000) {
    throw "Refusing QueryFasta > 500 MB ($([math]::Round($sizeBytes / 1MB, 1)) MB). Feed KB-MB assembled candidate contigs only, never raw unmapped reads."
}

$qPath = (Resolve-Path -LiteralPath $QueryFasta).Path
$qDir = Split-Path -Parent $qPath
$qName = Split-Path -Leaf $qPath

$tPath = (Resolve-Path -LiteralPath $TargetDb).Path
$tDir = Split-Path -Parent $tPath
$tName = Split-Path -Leaf $tPath

$oDir = Split-Path -Parent $OutTsv
if ($oDir -and -not (Test-Path -LiteralPath $oDir)) {
    New-Item -ItemType Directory -Force -Path $oDir | Out-Null
}
$oDirTarget = if ($oDir) { $oDir } else { "." }
$oDirAbs = (Resolve-Path -LiteralPath $oDirTarget).Path
$oName = Split-Path -Leaf $OutTsv

$tmpDir = Join-Path $oDirAbs "mmseqs_tmp"
New-Item -ItemType Directory -Force -Path $tmpDir | Out-Null

docker run --rm --name "wallaby-archive-mmseqs2-$PID" --memory=20g `
    -v "${qDir}:/in_q:ro" `
    -v "${tDir}:/in_db:ro" `
    -v "${oDirAbs}:/out:rw" `
    $Image easy-search "/in_q/$qName" "/in_db/$tName" "/out/$oName" "/out/mmseqs_tmp" `
    --search-type 3 `
    --split-memory-limit $SplitMemory `
    --threads $Threads `
    --format-output "query,target,pident,alnlen,evalue,bits,qstart,qend,qlen,tstart,tend"

if ($LASTEXITCODE -ne 0) {
    throw "MMseqs2 search failed with exit code $LASTEXITCODE"
}
Write-Host "Wrote MMseqs2 hits to $OutTsv"
