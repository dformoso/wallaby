# Resumes the 32-genome run (datasets/virus_wgs.toml) and leaves it running in the background, or says how it is doing.
#
#   .\tools\resume-virus-wgs.ps1            # start (or resume) the run
#   .\tools\resume-virus-wgs.ps1 -Status    # one screen: progress, disk, memory, processes. Reads only.
#   .\tools\resume-virus-wgs.ps1 -Stop      # stop the run's container (what is stamped is kept; a later start resumes)
#
# What a start does: starts Docker Desktop if it is not running; refuses to start a second run; starts the loop that drops the container's file
# cache every 90 s (without it the Docker VM's cache starved Windows and the owner's other session); starts wallaby.ps1 run with the settings the
# run was agreed with (14 threads, an 8 GB budget, 150 GB of reads in flight, SRA files from NCBI's open copy, reads on the Windows disk in
# outputs\.reads); writes process ids and logs under outputs\virus_wgs. wallaby.ps1 itself starts the host sampler and reuses the disk watchdog.
# The finished samples are stamped in the Docker volume wallaby_scratch, so a resumed run does not repeat them.
param([switch]$Status, [switch]$Stop)
$ErrorActionPreference = 'Stop'
$repo = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
Set-Location $repo
$out = Join-Path $repo 'outputs\virus_wgs'
$pids = Join-Path $out 'run.pids.txt'
New-Item -ItemType Directory -Force $out | Out-Null

function Alive($id) { [bool]($id -and (Get-Process -Id ([int]$id) -ErrorAction SilentlyContinue)) }
function DockerUp { cmd /c 'docker info >nul 2>nul'; $LASTEXITCODE -eq 0 }
function EngineContainer { if (DockerUp) { (docker ps -q --filter 'label=com.docker.compose.service=engine') -join '' } else { '' } }

if ($Status) {
    $docker = DockerUp
    "docker: $(if ($docker) { 'up' } else { 'DOWN' });  engine container: $(if ($docker -and (EngineContainer)) { 'running' } else { 'not running' })"
    $file = Join-Path $out 'out\status.json'
    if (Test-Path $file) {
        $s = Get-Content $file -Raw | ConvertFrom-Json
        $samples = @($s.samples.PSObject.Properties)
        $by = $samples | Group-Object { $_.Value.stage } | Sort-Object Count -Descending | ForEach-Object { "$($_.Name) $($_.Count)" }
        $age = [int]([DateTimeOffset]::UtcNow.ToUnixTimeSeconds() - [double]$s.time)
        "samples: $($samples.Count);  $($by -join ', ')"
        "status.json is $([math]::Round($age / 60, 1)) min old $(if ($age -gt 120) { '(nobody is writing it: the run is not alive)' })"
    } else { 'no status.json yet' }
    foreach ($log in (Get-ChildItem $out -Filter 'run-*.log' | Sort-Object LastWriteTime -Descending | Select-Object -First 1)) { "last line of $($log.Name): " + ((Get-Content $log.FullName -Tail 1) -join '') }
    if (Test-Path $pids) { Get-Content $pids | ForEach-Object { $n, $i = $_ -split '=', 2; if ($n -eq 'started') { "started $i" } else { "$n pid $i alive: $(Alive $i)" } } }
    $os = Get-CimInstance Win32_OperatingSystem
    "C: free {0:N0} GB;  free memory {1:N1} GB of {2:N1} GB" -f ((Get-PSDrive C).Free / 1GB), ($os.FreePhysicalMemory / 1MB), ($os.TotalVisibleMemorySize / 1MB)
    try { "kernel non-paged pool {0:N1} GB" -f ((Get-Counter '\Memory\Pool Nonpaged Bytes').CounterSamples[0].CookedValue / 1GB) } catch { }
    $wd = Join-Path $repo 'outputs\.host\watchdog.pid'
    "disk watchdog pid $(if (Test-Path $wd) { Get-Content $wd } else { '(none)' }) alive: $(if (Test-Path $wd) { Alive (Get-Content $wd) } else { $false })"
    'page: http://127.0.0.1:8765/ (while the run lives); file: outputs\virus_wgs\out\index.html'
    return
}

if ($Stop) {
    $c = EngineContainer
    if ($c) { docker stop $c | Out-Null; "stopped the engine container $c" } else { 'no engine container is running' }
    return
}

# ---- start ----
if (-not (DockerUp)) {
    'starting Docker Desktop ...'
    cmd /c 'docker desktop start >nul 2>nul'
    $ok = $false
    for ($i = 0; $i -lt 60; $i++) { if (DockerUp) { $ok = $true; break }; Start-Sleep -Seconds 5 }
    if (-not $ok) { throw 'Docker did not come up within 5 minutes' }
}
if (EngineContainer) { throw 'an engine container is already running: not starting a second run (use -Status)' }
$free = (Get-PSDrive C).Free / 1GB
if ($free -lt 200) { throw ("only {0:N0} GB free on C: (the run needs room for 150 GB of reads in flight and the watchdog stops it under 100 GB)" -f $free) }

$stamp = Get-Date -Format 'yyyyMMdd-HHmmss'
$log = Join-Path $out "run-$stamp.log"
$bash = 'C:\Program Files\Git\bin\bash.exe'
$loop = $null
if (Test-Path $bash) { $loop = Start-Process $bash -ArgumentList 'outputs/overnight/dropcache_loop.sh' -WindowStyle Hidden -PassThru } else { Write-Warning 'Git Bash not found: the cache-dropping loop was not started' }

$run = Start-Process powershell -WindowStyle Hidden -PassThru -RedirectStandardOutput $log -RedirectStandardError "$log.err" -ArgumentList @(
    '-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', 'wallaby.ps1', 'run', 'datasets/virus_wgs.toml',
    '--source', 'sra', '--reads-dir', '/wallaby/outputs/.reads', '--disk-gb', '150', '--threads', '14', '--memory-gb', '8',
    '--out', 'outputs/virus_wgs/out', '--serve', '8765')
@("run=$($run.Id)", "dropcache_loop=$(if ($loop) { $loop.Id })", "started=$stamp") | Set-Content $pids -Encoding ascii
"started: run pid $($run.Id), cache loop pid $(if ($loop) { $loop.Id } else { '(none)' }); log $log"
Start-Sleep -Seconds 60
"first lines of the log:"; Get-Content $log -TotalCount 8 -ErrorAction SilentlyContinue
if (-not (Alive $run.Id)) { Write-Warning "the run process has already ended: read $log and $log.err" }
