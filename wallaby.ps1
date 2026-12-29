# Runs the Wallaby engine in Docker, for example:  .\wallaby.ps1 run hpv16_rnaseq --serve 8765
# With --serve PORT the live page is published on localhost:PORT, for this PC only.
# During a run a second program, tools\host-sampler.ps1, records what Windows sees of the CPU, memory
# and graphics card into outputs\.host\host.csv. The engine reads it into its report. It is stopped here
# when the run ends.
Set-Location $PSScriptRoot
$command = if ($args.Count -gt 0) { [string]$args[0] } else { '' }

$sampler = $null
$watchdog = $null
if ($command -in 'run', 'bench') {
    $script = Join-Path $PSScriptRoot 'tools\host-sampler.ps1'
    $csv = Join-Path $PSScriptRoot 'outputs\.host\host.csv'
    $sampler = Start-Process powershell -WindowStyle Hidden -PassThru -ArgumentList '-NoProfile', '-File', "`"$script`"", '-Path', "`"$csv`""
}
if ($command -eq 'run') {
    # A watchdog keeps an eye on the free space of C: for as long as the run lasts, and stops the containers of this project if it falls under
    # the floor (100 GB, or WALLABY_DISK_FLOOR_GB), so that Windows and the other programs never run out of disk. One that is already
    # running (its process id is in outputs\.host\watchdog.pid) is left alone, and is not stopped when the run ends.
    $pidFile = Join-Path $PSScriptRoot 'outputs\.host\watchdog.pid'
    $running = (Test-Path $pidFile) -and (Get-Process -Id ([int](Get-Content $pidFile)) -ErrorAction SilentlyContinue)
    if (-not $running) {
        $floor = if ($env:WALLABY_DISK_FLOOR_GB) { $env:WALLABY_DISK_FLOOR_GB } else { '100' }
        $script = Join-Path $PSScriptRoot 'tools\disk-watchdog.ps1'
        $watchdog = Start-Process powershell -WindowStyle Hidden -PassThru -ArgumentList '-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', "`"$script`"", '-StopBelowGB', $floor
        New-Item -ItemType Directory -Force (Split-Path $pidFile) | Out-Null
        $watchdog.Id | Set-Content $pidFile -Encoding ascii
    }
}

# The graphics card is passed to the engine only where there is one to pass.
$files = @('-f', 'compose.yaml')
if (Get-Command nvidia-smi -ErrorAction SilentlyContinue) { $files += @('-f', 'compose.gpu.yaml') }

# The page is published only when it is asked for.
$ports = @()
$at = [array]::IndexOf([string[]]$args, '--serve')
if ($at -ge 0 -and ($at + 1) -lt $args.Count) {
    $port = [string]$args[$at + 1]
    $ports = @('-p', "127.0.0.1:${port}:${port}")
}

# WALLABY_SITE names a folder of page sources to use in place of wallaby\site for this run: a run that lasts hours keeps its live page steady
# while the sources of the page are being worked on.
$extra = @()
if ($env:WALLABY_SITE) { $extra += @('-v', "$($env:WALLABY_SITE):/wallaby/wallaby/site:ro") }
if ($env:WALLABY_ARCHIVE_MOUNT) {
    New-Item -ItemType Directory -Force $env:WALLABY_ARCHIVE_MOUNT | Out-Null
    $extra += @('-v', "$($env:WALLABY_ARCHIVE_MOUNT):/archive")
}

$runArgs = @($args)
if ($command -eq 'run') {
    for ($i = 0; $i -lt ($runArgs.Count - 1); $i++) {
        if ($runArgs[$i] -eq '--reads-dir' -and $runArgs[$i + 1] -eq '/wallaby/outputs/.reads') {
            $runArgs[$i + 1] = '/work/reads'
        }
    }
}

try {
    docker compose @files run --rm @ports @extra engine @runArgs
    $code = $LASTEXITCODE
}
finally {
    if ($sampler) { Stop-Process -Id $sampler.Id -Force -ErrorAction SilentlyContinue }
    if ($watchdog) {
        Stop-Process -Id $watchdog.Id -Force -ErrorAction SilentlyContinue
        Remove-Item -Path $pidFile -Force -ErrorAction SilentlyContinue
    }
}
exit $code
