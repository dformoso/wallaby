# Reads this PC's CPU, memory and graphics card once a second into a CSV while the engine runs.
# The engine merges the file into its run record. It is needed because inside Docker's Linux machine
# the graphics card's load cannot be read, and because Windows' own figure is the one that says
# how busy the PC was, whatever else was running on it.
# Each figure is written on its own: when the graphics card cannot be read, the CPU and memory still are.
# Numbers are written with a dot whatever the language of Windows, so that the engine can read them.
param([Parameter(Mandatory)][string]$Path, [int]$Seconds = 1, [int]$Minutes = 0)  # -Minutes stops it by itself after that long; 0 runs until it is stopped

$invariant = [System.Globalization.CultureInfo]::InvariantCulture
New-Item -ItemType Directory -Force (Split-Path $Path) | Out-Null
# Preserve up to 26 hours of prior host readings across container restarts (instead of truncating to 0),
# while bounding file size cleanly so Telemetry.attach_host stays fast.
$header = "epoch,cpu,memory_gb,gpu,gpu_memory_gb,gpu_watts"
$keepFrom = ([DateTimeOffset]::UtcNow.ToUnixTimeSeconds()) - 93600
if (Test-Path $Path) {
    try {
        $kept = New-Object System.Collections.Generic.List[string]
        $kept.Add($header)
        $fsIn = New-Object System.IO.FileStream($Path, [System.IO.FileMode]::Open, [System.IO.FileAccess]::Read, [System.IO.FileShare]::ReadWrite)
        try {
            $sr = New-Object System.IO.StreamReader($fsIn, [System.Text.Encoding]::ASCII)
            $null = $sr.ReadLine()
            while (-not $sr.EndOfStream) {
                $ln = $sr.ReadLine()
                if (-not $ln) { continue }
                $comma = $ln.IndexOf(',')
                if ($comma -le 0) { continue }
                $ep = 0.0
                if ([double]::TryParse($ln.Substring(0, $comma), [System.Globalization.NumberStyles]::Float, $invariant, [ref]$ep) -and $ep -ge $keepFrom) {
                    $kept.Add($ln)
                }
            }
            $sr.Close()
        } finally {
            $fsIn.Close()
        }
        $tmp = "$Path.tmp"
        [System.IO.File]::WriteAllLines($tmp, $kept, [System.Text.Encoding]::ASCII)
        Move-Item -Path $tmp -Destination $Path -Force
    } catch {}
}
# One handle for the whole run, shared with readers. OpenOrCreate + Seek(End) appends seamlessly without truncating.
$existed = (Test-Path $Path) -and ((Get-Item $Path).Length -gt 0)
$stream = New-Object System.IO.FileStream($Path, [System.IO.FileMode]::OpenOrCreate, [System.IO.FileAccess]::Write, [System.IO.FileShare]::ReadWrite)
[void]$stream.Seek(0, [System.IO.SeekOrigin]::End)
$writer = New-Object System.IO.StreamWriter($stream, [System.Text.Encoding]::ASCII)
$writer.AutoFlush = $true
if (-not $existed) { $writer.WriteLine($header) }
$total = (Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory / 1GB
$until = if ($Minutes -gt 0) { (Get-Date).AddMinutes($Minutes) } else { $null }

# A number as text with the given format, or nothing when the text is not a number (nvidia-smi prints [N/A]).
function Format-Reading($text, $format, $scale = 1.0) {
    $value = 0.0
    $style = [System.Globalization.NumberStyles]::Float
    if ([double]::TryParse(([string]$text).Trim(), $style, $invariant, [ref]$value)) {
        return ($value * $scale).ToString($format, $invariant)
    }
    return ''
}

Get-Counter -Counter '\Processor Information(_Total)\% Processor Utility', '\Memory\Available MBytes' -SampleInterval $Seconds -Continuous | ForEach-Object {
    $values = @{}
    foreach ($each in $_.CounterSamples) { $values[($each.Path -split '\\')[-1]] = $each.CookedValue }
    $graphics = @((nvidia-smi --query-gpu=utilization.gpu,memory.used,power.draw --format=csv,noheader,nounits 2>$null) -split ',\s*')
    while ($graphics.Count -lt 3) { $graphics += '' }
    $epoch = ([DateTimeOffset]$_.Timestamp).ToUnixTimeMilliseconds() / 1000
    $cpu = Format-Reading ([math]::Min(100, $values['% processor utility'])) 'F1'
    $memory = Format-Reading ($total - $values['available mbytes'] / 1024) 'F2'
    $line = @(
        $epoch.ToString('F1', $invariant), $cpu, $memory,
        (Format-Reading $graphics[0] 'F1'), (Format-Reading $graphics[1] 'F2' (1 / 1024)), (Format-Reading $graphics[2] 'F1')
    ) -join ','
    [void]$stream.Seek(0, [System.IO.SeekOrigin]::End)  # a second sampler may have started the file over: write at its end, not at an old place
    $writer.WriteLine($line)
    if ($until -and (Get-Date) -gt $until) { break }
}
