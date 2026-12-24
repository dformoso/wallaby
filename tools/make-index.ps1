# Writes outputs\index.html: the landing page of the static server (http://127.0.0.1:8770/): one line for every results page under outputs\ (it refreshes itself every minute).
$repo = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$rows = foreach ($d in Get-ChildItem (Join-Path $repo 'outputs') -Directory | Sort-Object LastWriteTime -Descending) {
    $page = Join-Path $d.FullName 'out\index.html'
    if (-not (Test-Path $page)) { continue }
    $info = ''
    $sf = Join-Path $d.FullName 'out\status.json'
    if (Test-Path $sf) { try { $s = Get-Content $sf -Raw | ConvertFrom-Json; $n = @($s.samples.PSObject.Properties); $done = @($n | Where-Object { $_.Value.stage -eq 'done' }).Count; $info = "$done of $($n.Count) samples done" } catch { } }
    '<tr><td><a href="{0}/out/index.html">{0}</a></td><td>{1}</td><td>{2}</td></tr>' -f $d.Name, $info, (Get-Item $page).LastWriteTime.ToString('yyyy-MM-dd HH:mm')
}
$html = @"
<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><meta http-equiv="refresh" content="60">
<title>Wallaby results</title>
<style>:root{color-scheme:light dark}body{font:16px/1.5 system-ui,sans-serif;max-width:46rem;margin:3rem auto;padding:0 1rem}h1{font-size:1.6rem}table{border-collapse:collapse;width:100%}td{padding:.4rem .6rem;border-bottom:1px solid #8884}a{color:#2f6fe4}p{color:#888}</style></head>
<body><h1>Wallaby results</h1>
<p>One page for each batch of genomes; a page follows its run while the run lives. Written $(Get-Date -Format 'yyyy-MM-dd HH:mm').</p>
<table><tr><th align="left">Batch</th><th align="left">Progress</th><th align="left">Page written</th></tr>
$($rows -join "`n")
</table>
<p>Live view of the batch that is running now: <a href="http://127.0.0.1:8765/">http://127.0.0.1:8765/</a></p></body></html>
"@
[IO.File]::WriteAllText((Join-Path $repo 'outputs\index.html'), $html, (New-Object Text.UTF8Encoding($false)))
