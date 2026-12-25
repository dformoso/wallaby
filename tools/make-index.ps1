param([string]$Dataset = 'transposon_hgt_300')
# Writes outputs\index.html: the front page of the static server (http://127.0.0.1:8770/). There is ONE site, the page of the active dataset (outputs\<Dataset>\out),
# so the front page only sends the reader there.
$repo = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$html = "<!DOCTYPE html><html lang=`"en`"><head><meta charset=`"utf-8`"><meta name=`"viewport`" content=`"width=device-width, initial-scale=1`"><meta http-equiv=`"refresh`" content=`"0; url=$Dataset/out/index.html`"><title>Wallaby results</title></head><body><p><a href=`"$Dataset/out/index.html`">Wallaby results: all genomes on one page</a></p></body></html>"
[IO.File]::WriteAllText((Join-Path $repo 'outputs\index.html'), $html, (New-Object Text.UTF8Encoding($false)))
