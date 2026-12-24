# Reads this PC's CPU, memory and graphics card once a second into a CSV while the engine runs.
# The engine merges the file into its run record. It is needed because inside Docker's Linux machine
# the graphics card's load cannot be read, and because Windows' own figure is the one that says
# how busy the PC was, whatever else was running on it.
# Each figure is written on its own: when the graphics card cannot be read, the CPU and memory still are.
# Numbers are written with a dot whatever the language of Windows, so that the engine can read them.
param([Parameter(Mandatory)][string]$Path, [int]$Seconds = 1, [int]$Minutes = 0)  # -Minutes stops it by itself after that long; 0 runs until it is stopped

$invariant = [System.Globalization.CultureInfo]::InvariantCulture
New-Item -ItemType Directory -Force (Split-Path $Path) | Out-Null
# One handle for the whole run, shared with readers. Add-Content opened and closed the file every second and, when it met a reader or a
# second sampler at the wrong moment, could hang while holding it: the engine could then neither read the file nor write status.json.
$stream = New-Object System.IO.FileStream($Path, [System.IO.FileMode]::Create, [System.IO.FileAccess]::Write, [System.IO.FileShare]::ReadWrite)
$writer = New-Object System.IO.StreamWriter($stream, [System.Text.Encoding]::ASCII)
$writer.AutoFlush = $true
$writer.WriteLine("epoch,cpu,memory_gb,gpu,gpu_memory_gb,gpu_watts")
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
