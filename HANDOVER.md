# HANDOVER: Wallaby

> **Snapshot:** `2026-12-27 ~08:45 (UTC+11)` · **Branch:** `rewrite-2026-12` (code HEAD `1710014`; `master` is at `28729d9`)
>
> **Maintenance rule:** Every agent working in this repository **must keep `HANDOVER.md` up to date** whenever starting or stopping daemons, changing schedules or resource limits, rebuilding live services, or receiving new standing instructions from the owner. Update the timestamp above, the process/PID tables in §1, and the cohort/disk counts in §2.

Wallaby finds lateral gene transfer (human viruses, phages, bacterial/non-human transposons, and lab-vector decoys integrated into human hg38) from paired-end short-read and long-read WGS. The 2021 WDL/Cromwell pipeline (`workflows/`) is retained for reference only; active work uses the Python engine (`wallaby/`, Docker images `dformoso/wallaby-engine:2026.12` and `:2026.12-gpu`) and single-file static website (`wallaby/site/`, `wallaby/report.py`).

---

## 0. Standing Instructions & Hard Rules (Read First)

### Git & privacy
- **Stay on `rewrite-2026-12`.** Running `git switch master` removes the entire rewrite from the working tree (it stays safe on the branch).
- **NEVER `git push`** without explicit owner approval. `origin` (`https://github.com/dformoso/wallaby.git`) is **PUBLIC** (`isPrivate: false`).
- **NEVER `git clean -fdx`.** `outputs/` is git-ignored and holds live results, logs, backups, and host telemetry.
- **Do not stage or commit** runtime/local files: `outputs/*`, `datasets/sample_metadata.json`, `datasets/transposon_hgt_300.toml`, `datasets/virus_wgs.toml`, `datasets/queue/`, `datasets/queue_te/`, `datasets/addons/`, `datasets/cohort_5000_*`, `datasets/te_cohort_metadata.json`, `datasets/backfill_reserve_metadata.json`, `data/mmseqs2_db/`, `data/ref_genomes/screen_v3/donors.gff`, `data/ref_genomes/screen_v4_addon/`, `data/ref_genomes/sentinel/`, or `docs/handover/history/`.

### Processes & shared PC
- **Do NOT stop, kill, or restart running Wallaby daemons or Docker containers** unless the owner asks (or at a safe batch boundary noted in §1).
- **NEVER kill processes by name** (`Stop-Process -Name python` or `-Name node`). The owner's other AI session (**Rollie v2**) and other desktop tools share this PC. Stop only processes you started, by exact PID.

### Bandwidth & schedule windows (owner-mandated)
- **Daytime `07:00–23:00` local time:** Total pipeline downloads capped at **≤ 50 Mbps**. `tools/bandwidth-schedule.ps1` writes `outputs/.download_limit_kbps` (`1041` KB/s per `aria2c` process across 6 concurrent downloads), reloaded live without dropping connections.
- **Nighttime `23:00–07:00` local time:** Uncapped full speed (`outputs/.download_limit_kbps` removed).
- **Long-read cohort (`tools/run_longread_cohort.ps1 -NightOnly`):** Downloads **only** during `23:00–07:00`, pauses cleanly at `07:00`, and retains partial `.sra` files in `/work/longread_tmp/<acc>/` inside Docker volume `wallaby_scratch` to resume at `23:00`.

### Cohort target & archive policy
- **Target: full `5,000` WGS** (`4,950` Illumina + `50` HiFi/ONT long-read; `cohort_target = 5000` reflected everywhere including the UI).
- **Profile B conservative archiving:** Keep non-reference, discordant, soft-clipped, and unmapped pairs as `.wra.cram` + `.wra.json` sidecars on external 4 TB drive `D:\wallaby_archive` (~1.6–2.0 GB/genome) so offline re-screening and reruns work without re-downloading. Delete raw `.sra` files immediately after scanning.

### Shell, Python & Docker
- **Shell:** Windows 11 **PowerShell 5.1** (use `;`, not `&&` or `||`). Use single-quoted here-strings (`@' ... '@ | python3.14 -`) for inline Python so PowerShell 5.1 does not strip double quotes.
- **Host Python:** Always `python3.14` (standard library only; `python`/`python3` are Windows Store stubs).
- **Bioinformatics / engine / `pytest`:** Run inside Docker (`dformoso/wallaby-engine:2026.12` or `:2026.12-gpu`) with `-v C:/Users/gaming/programming/wallaby:/wallaby -w /wallaby -e PYTHONPATH=/wallaby`.

### Website & UI standing rules
- Single self-contained HTML bundle (`wallaby/report.py` + `wallaby/site/`). Hard code budget: **`PAGE_CODE_LIMIT = 640,000 B`** (enforced by `tests/test_report.py`).
- Plain English, concise, **no walls of text** — prefer bullets, tables, stat cards, and hover tooltips (viruses, genes, donors, BioSample metadata, metrics).
- Use full wide-monitor width (no narrow text-wrapping `max-width` caps).
- Keep all nav tabs top-level (no `More` dropdown).
- Always show all screened library categories, core modalities (`Bulk WGS`, `Clonal`, `HiFi`, `ONT`, plus `WGA` when present), and all 5 contexts (`Mucosal`, `Oral`, `Inflamed`, `Intracellular`, `Other`), dimmed at `0` (`.chip.zero`).
- Keep reload flash-free (no `#prelude` table or theme flash before first paint) and `#/run` live updates in-place (no 3-second full-view reload blink).
- Keep removed clutter deleted: no cross-folder `Live Illumina →` / `Enriched →` links in the Dataset row, no redundant failed-samples banner, and no `Sort: checks/engine` toggle.

### Communication
- Concise, plain English, clickable `file:///` links with forward slashes.

---

## 1. Live Processes, Containers & URLs

Verified `2026-12-27 ~08:45 (UTC+11)`.

### Live web URLs (`wallaby-static`, `127.0.0.1:8770`, mounts `outputs -> /o`)
- `http://127.0.0.1:8770/` — redirects to `transposon_hgt_300/out/index.html`
- `http://127.0.0.1:8770/transposon_hgt_300/out/index.html` — Live Illumina cohort
- `http://127.0.0.1:8770/transposon_hgt_300/out_enriched/index.html` — Enriched cohort (Illumina + sentinel + de novo + MMseqs2 + v4 rescan + long-read; polls `../out/status.json` and `../out/addons_status.json`)

### Running Docker containers

| Container ID | Name | Image | Status / Ports | Purpose |
| --- | --- | --- | --- | --- |
| `a1003b48f645` | `wallaby-engine-run-8eab8711671b` | `dformoso/wallaby-engine:2026.12-gpu` | Up ~12 h (since `2026-12-26 20:40`) | Illumina batch 1 of `transposon_hgt_300` (`33` done, `9` failed, `6` reading of `48`) |
| `bdbf9b0d8ca3` | `wallaby-static` | `dformoso/wallaby-engine:2026.12` | Up ~21 h · `127.0.0.1:8770->8770/tcp` | Read-only static HTTP server (`-m http.server 8770 --directory /o --bind 0.0.0.0`) |

### Running host PowerShell daemons

| Script / Role | PID (Wrapper) | Started | PID File | Log File(s) | Exact Flags / Notes |
| --- | --- | --- | --- | --- | --- |
| `tools\keep-going.ps1` | `42704` (`41976`) | `2026-12-26 12:43:10` | `outputs\queue\keep-going.pid` | `outputs\queue\keep-going.log`, `outputs\queue\transposon_hgt_300.log` | `-Run -Dataset transposon_hgt_300 -QueueDir datasets\queue_te -Threads 32 -DiskGB 1000 -Downloads 6 -InFlight 8 -ArchiveMount D:\wallaby_archive -ArchiveDir /archive -StopWhenEmpty` |
| `tools\watch_archive.ps1` | `16964` (`34656`) | `2026-12-26 19:47:04` | `outputs\transposon_hgt_300\addons\watch-archive.pid` | `outputs\transposon_hgt_300\addons\watch-archive.log` | `-Watch -Threads 4` (runs `sentinel-scan`, `denovo-scan`, `MMseqs2`, `rescan-archive`, then `wallaby rerank` → `out_enriched/`) |
| `tools\bandwidth-schedule.ps1` | `46416` (`14284`) | `2026-12-26 20:39:32` | `outputs\queue\bandwidth-schedule.pid` | `outputs\queue\bandwidth-schedule.log` | `-Run -DayMbps 50 -Downloads 6 -StartHour 7 -EndHour 23 -PollSeconds 30` (control file: `outputs\.download_limit_kbps` = `1041` daytime) |
| `tools\run_longread_cohort.ps1` | `29220` (`42188`) | `2026-12-27 05:43:40` | `outputs\longread_addon\longread-runner.pid` | `outputs\longread_addon\longread-runner.log` | `-NightOnly -Threads 4` (paused `07:00–23:00`; partial `SRR24181842` `112.1 GB` SRA kept in `/work/longread_tmp/SRR24181842` for resume at `23:00`) |
| Docker Desktop keep-alive | `3476` | — | — | — | Keeps Docker Desktop alive (`while ($true) { Start-Sleep -Seconds 30 }`) |

Child processes spawned by `keep-going.ps1` (`42704`): `host-sampler.ps1` (PID `15800`), `disk-watchdog.ps1 -StopBelowGB 100` (PID `32384`, `outputs\.host\watchdog.pid`), `docker.exe compose` (`44452`) / `docker-compose.exe` (`35764`), and `dropcache_loop.sh` (`outputs/overnight/dropcache_loop.sh`).

**Stale leftover PID files (NOT active daemons):** `outputs\test-full.pid` (`8152`), `outputs\virus_wgs\finisher.pid` (`29172`).

> [!IMPORTANT]
> **In-memory script drift on 3 running PowerShell daemons.** PowerShell caches `.ps1` contents at process startup:
> 1. **`keep-going.ps1` (PID `42704`, started `2026-12-26 12:43`)** predates `09d5a2e` (`2026-12-27 05:45`). Its in-memory loop still passes `--reads-dir /wallaby/outputs/.reads` (Windows 9p, causing the 9 transient `fastq-dump exit 3` failures in batch 1) and omits `--prune-master` when calling `tools\backfill_failed.py`. **Do NOT kill `a1003b48f645` mid-batch unless asked.** Once batch 1 finishes, restart `keep-going.ps1` so batch 2+ picks up `--reads-dir /work/reads` (ext4 in `wallaby_scratch`), `--prune-master`, `wallaby/stream.py` 3× slice retries, and `wallaby/cli.py` 30-min telemetry tail.
> 2. **`watch_archive.ps1` (PID `16964`, started `2026-12-26 19:47`)** predates `000f1d5` (`2026-12-27 06:21`). It still screens archives and rebuilds `out_enriched/index.html`, but does not invoke `tools/write_addons_status.py` (leaving `addons_status.json` stale from `06:21`). Safe to restart while idle between samples.
> 3. **`run_longread_cohort.ps1` (PID `29220`, started `2026-12-27 05:43`)** already uses S3 `aria2c`, `/work/longread_tmp`, and `-NightOnly` pause, but predates `000f1d5`'s `write_addons_status.py` hook by 38 min. Safe to restart during daytime sleep (`07:00–23:00`).
> 4. **`bandwidth-schedule.ps1` (PID `46416`)** matches `99e60bf` and is fully current.

---

## 2. Cohort, Archive, Results & Disk State

Verified `2026-12-27 ~08:45 (UTC+11)`.

### 5,000-WGS cohort layout
- **Active Illumina batch:** `48` runs in `datasets/transposon_hgt_300.toml` (`33` done, `9` failed on legacy Windows 9p, `6` reading).
- **Queued Illumina batches:** `4,902` runs across `197` files in `datasets/queue_te/` (`q_backfill_002.toml`, `te_002b_mucosal.toml`, `te_002c_retry.toml`, `te_003.toml`..`te_196.toml`).
- **Long-read cohort:** `50` runs (`13` HiFi, `37` ONT) in `datasets/addons/addon_longread.toml` (`0` finished so far; `SRR24181842` paused at `07:00`).
- **Backfill reserve pool:** `101` S3-verified deep WGS candidates in `datasets/backfill_reserve_metadata.json`. `tools/backfill_failed.py` retries transient-FS failures once via `q_retry_*.toml` before replacing permanently failed runs to maintain the `4,950` Illumina target.

### Reference & donor libraries
- **Human recipient:** `data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz` (cross-checked against T2T-CHM13v2.0 `hs1.fa.gz`, 0 shared 25-mers), `data/annotation/gencode.v50.genes_exons.gtf.gz`, `data/annotation/hg38.rmsk.te.bed.gz`, `data/annotation/hg38.cpgIslandExt.bed`.
- **Primary Illumina library:** `data/ref_genomes/screen_v3/` (`8,220` sequences: human viruses/phages, bacterial-only transposons, shared transposons RepeatMasker-gated, lab-vector decoys, 3 eukaryotic controls).
- **Offline add-on screens (`watch_archive.ps1`):** `sentinel-scan` (`data/ref_genomes/sentinel/sentinel_index.json`), `denovo-scan`, `MMseqs2 easy-search` (`data/mmseqs2_db/wallaby_nt`), `rescan-archive` (`data/ref_genomes/screen_v4_addon/donors.fa`), then `wallaby rerank` → `outputs/transposon_hgt_300/out_enriched/`.

### Live results & archive snapshot
- **`outputs/transposon_hgt_300/out/results.json`** (`2026-12-26T21:41:43+00:00`, `48` samples): `27,599` transfers — `10` Confirmed, `5` Probable, `7,555` Possible, `20,029` Weak (`15` putative C+P in `9/48` samples: `5` KSHV, `4` HIV-1, `3` HPV18, `2` HHV-6B, `1` HAdV-5).
- **`outputs/transposon_hgt_300/out_enriched/results.json`** (`2026-12-26T21:34:39+00:00`, `48` samples, `enriched: true`): `39,933` transfers — `10` Confirmed, `297` Probable, `7,703` Possible, `31,923` Weak (`307` putative C+P in `15/48` samples).
- **`D:\wallaby_archive`:** `6` `.wra.cram` archives (`9.88 GB`), `6/6` screened (`sentinel`: `6`, `denovo_total_sites`: `36,428`, `denovo_foreign_loci`: `36,380`, `rescan_v4_loci`: `1,509`, `longread_calls`: `0`).
- **`outputs/transposon_hgt_300/out/addons_status.json`:** Currently stale from `2026-12-27 06:21` (4 CRAMs) due to script drift on `watch_archive.ps1` / `run_longread_cohort.ps1` (refresh command in §4).

### Disk, memory & Docker volumes
- **`C:\`:** `722.5 GB` (`672.9 GiB`) free / `1,999.1 GB`
- **`D:\`:** `3,990.8 GB` (`3,716.7 GiB`) free / `4,000.7 GB`
- **Host RAM:** `27.7 GB` free / `63.7 GB`
- **Kernel non-paged pool:** `8.8 GB` (`keep-going.ps1` halts automatically at `30 GB`)
- **Docker volumes:** `wallaby_scratch` `173.6 GB` (holds indexes, stamps, and `/work/longread_tmp`), `wallaby_work` `785.6 MB`, `wallaby_pkgs` `6.8 MB`

---

## 3. Architecture, Codebase Map & Recent Milestones

### Repository layout
- `wallaby/` — Python engine (`cli.py`, `pipeline.py`, `stream.py`, `fetch.py`, `gate.py`, `gpu_gate.py`, `evidence.py`, `loci.py`, `rank.py`, `results.py`, `transposon.py`, `clonality.py`, `sentinel.py`, `denovo.py`, `report.py`).
- `wallaby/site/` — Single-page results UI compiled and minified by `wallaby/report.py` (`index.html`, `style.css`, `js/*.js`).
- `tools/` — Daemons & helpers (`keep-going.ps1`, `watch_archive.ps1`, `bandwidth-schedule.ps1`, `run_longread_cohort.ps1`, `write_addons_status.py`, `backfill_failed.py`, `host-sampler.ps1`, `disk-watchdog.ps1`, `shrink-docker-disk.ps1`, `backup-docker.ps1`, `page-units.mjs`, `make-index.ps1`, dataset/library builders).
- `tests/` — Engine and website test suites (`test_report.py`, `test_results.py`, `test_denovo.py`, `test_sentinel.py`, etc.).
- `datasets/` — Dataset TOMLs, BioSample metadata, `queue_te/`, `addons/addon_longread.toml`, `backfill_reserve_metadata.json`.
- `data/` — Reference genomes, donor libraries (`screen_v2/`, `screen_v3/`, `screen_v4_addon/`, `sentinel/`), GENCODE/RepeatMasker/CpG annotations, `mmseqs2_db/`.
- `docs/` — Technical docs (`assessment.md`, `gpu.md`, `human-reference.md`, `transposons.md`, `results-format.md`, `website-redo.md`) and `docs/handover/` (`08-website.md`, `memory/`, untracked `history/`).
- `workflows/`, `docker/*`, `dash/`, `notebooks/` — Original 2021 WDL/Cromwell pipeline kept for reference.
- `outputs/` (git-ignored) — Live results (`transposon_hgt_300/out/`, `out_enriched/`), prior runs (`virus_wgs/`, `overnight_screen/`), `longread_addon/`, `queue/`, `.host/`, `rescue_2026-12-23/` (verified snapshot + `verify.ps1`), `docker-backup/`.

### Recent commits on `rewrite-2026-12` (unpushed)
- `1710014` — Fixed `#/run` striped CPU heatmap, gapped long-run line charts, clipped `"CPU (32)"` label (`seriesStep()`, `textAlign = "left"` in `48-run.js`), and expanded `cli.py:heartbeat()` telemetry to a 30-min rolling tail.
- `718c711` — Removed cross-folder `Live Illumina →` / `Enriched →` links from `datasetLine()` (`40-insertions.js`).
- `918ab7c` — Routed `/out_enriched/` status polling to `../out/status.json` (`app.js`), fixing the false `"No contact"` banner.
- `34ddc4b` — Always show all library categories, core modalities (`Bulk WGS`, `Clonal`, `HiFi`, `ONT`, plus `WGA` when present), and all 5 contexts dimmed at `0` (`.chip.zero`).
- `57d439d` — Wrapped `#/samples` filter bars in `.filters` to match Overview spacing.
- `48327c1` — Removed `"Sort: checks · switch to engine"` toggle (`?order=engine` retained quietly).
- `d0ec59e` — Removed redundant failed-samples banner and narrow text-wrapping `max-width` caps across `style.css`.
- `b2d8bf4` — Eliminated `#prelude` table and theme flash on reload via synchronous `<head>` boot script.
- `000f1d5` — Added multi-select Modality/Context/Proof filters, `By modality`/`By context` Overview grouping, sentinel QC, long-read pileup + 5mC + contig cards, `write_addons_status.py` + `#/run` add-ons panel, and JS comment/punct compaction in `report.py`.
- `324ee3f` — Eliminated `#/run` 3 s full-view reload blink via in-place `updateRunLive()`.
- `09d5a2e` — Switched `keep-going.ps1` to `/work/reads` + `--prune-master`, added 3× slice retries in `stream.py`, `4,950` backfill reserve, and S3 `aria2c` night-only long-read runner.
- `99e60bf` — Switched daytime 50 Mbps cap to live-reloaded `aria2c` limit file (`outputs/.download_limit_kbps`), dropping legacy `tc` ingress shaping.

### Reading order for deeper context
1. `docs/handover/history/owner-messages.md` — owner's verbatim requests (untracked on purpose).
2. `docs/handover/memory/wallaby-engine-rewrite.md` — measured engine facts, decisions, and non-obvious lessons.
3. `docs/handover/08-website.md` and `docs/results-format.md` — UI design and tier/evidence contract.
4. `docs/assessment.md`, `docs/gpu.md`, `docs/human-reference.md`, `docs/transposons.md`.

---

## 4. Standard Commands & Cheat Sheet (PowerShell 5.1)

### Daemon status, stop & restart
```powershell
# Status checks (read-only)
.\tools\keep-going.ps1 -Status -QueueDir datasets\queue_te -ArchiveMount D:\wallaby_archive
.\tools\watch_archive.ps1 -Status
.\tools\bandwidth-schedule.ps1 -Status
.\tools\run_longread_cohort.ps1 -Status
docker ps --format "table {{.ID}}\t{{.Names}}\t{{.Image}}\t{{.Status}}\t{{.Ports}}"

# Stop commands (only when owner asks or at a safe batch/idle boundary)
.\tools\keep-going.ps1 -Stop
.\tools\watch_archive.ps1 -Stop
.\tools\bandwidth-schedule.ps1 -Stop
.\tools\run_longread_cohort.ps1 -Stop

# Exact restart commands (detached / background via PowerShell)
.\tools\keep-going.ps1 -Dataset transposon_hgt_300 -QueueDir datasets\queue_te -Threads 32 -DiskGB 1000 -Downloads 6 -InFlight 8 -ArchiveMount D:\wallaby_archive -ArchiveDir /archive -StopWhenEmpty
Start-Process powershell -WindowStyle Hidden -ArgumentList '-NoProfile','-ExecutionPolicy','Bypass','-File','tools\watch_archive.ps1','-Watch','-Threads','4'
Start-Process powershell -WindowStyle Hidden -ArgumentList '-NoProfile','-ExecutionPolicy','Bypass','-File','tools\bandwidth-schedule.ps1','-Run','-DayMbps','50','-Downloads','6','-StartHour','7','-EndHour','23','-PollSeconds','30'
Start-Process powershell -WindowStyle Hidden -ArgumentList '-NoProfile','-ExecutionPolicy','Bypass','-File','tools\run_longread_cohort.ps1','-NightOnly','-Threads','4'
```

### Static site server & live page rebuilds
```powershell
# Recreate wallaby-static on 127.0.0.1:8770 if stopped
docker run -d --name wallaby-static --restart unless-stopped -p 127.0.0.1:8770:8770 -v C:/Users/gaming/programming/wallaby/outputs:/o:ro dformoso/wallaby-engine:2026.12 -m http.server 8770 --directory /o --bind 0.0.0.0

# Refresh addons_status.json on demand
python3.14 tools\write_addons_status.py

# Atomic rebuild of out/index.html and out_enriched/index.html (no Docker needed)
@'
import json, pathlib
from wallaby.report import write_page
for sub in ("outputs/transposon_hgt_300/out", "outputs/transposon_hgt_300/out_enriched"):
    d = pathlib.Path(sub)
    data = json.loads((d / "results.json").read_text(encoding="utf-8"))
    tmp = d / "index.html.tmp"
    write_page(data, tmp)
    tmp.replace(d / "index.html")
    print("rebuilt", d / "index.html", (d / "index.html").stat().st_size)
'@ | python3.14 -
```

### Verification & tests
```powershell
# JS syntax & unit checks (host Node)
Get-ChildItem wallaby\site\js\*.js | ForEach-Object { node --check $_.FullName }
node tools\page-units.mjs

# Targeted pytest in Docker (fast)
docker run --rm --memory 6g -e PYTHONPATH=/wallaby -v C:/Users/gaming/programming/wallaby:/wallaby -w /wallaby --entrypoint python3 dformoso/wallaby-engine:2026.12 -m pytest tests/test_report.py tests/test_results.py tests/test_denovo.py tests/test_sentinel.py -q -p no:cacheprovider

# Full pytest suite in Docker (~5-6 min)
docker run --rm --memory 8g -e PYTHONPATH=/wallaby -v C:/Users/gaming/programming/wallaby:/wallaby -w /wallaby --entrypoint python3 dformoso/wallaby-engine:2026.12 -m pytest tests -q -p no:cacheprovider
```

### Machine health, rescue & backups
```powershell
# Host RAM & kernel non-paged pool (keep-going halts at 30 GB)
$os = Get-CimInstance Win32_OperatingSystem
$pool = (Get-Counter '\Memory\Pool Nonpaged Bytes').CounterSamples[0].CookedValue / 1GB
"Free RAM: $([math]::Round($os.FreePhysicalMemory/1MB,1)) GB | Non-paged pool: $([math]::Round($pool,1)) GB"

# Windows sign-in lockout counter (should be 0)
(Get-CimInstance Win32_NetworkLoginProfile | Where-Object Name -like '*\gaming').BadPasswordCount

# Rescue copy integrity check & Docker volume/image backup
powershell -ExecutionPolicy Bypass -File outputs\rescue_2026-12-23\verify.ps1
.\tools\backup-docker.ps1
```

---

## 5. Hardware, Hazards & Gotchas

- **Machine specs:** AMD Ryzen 9 9950X3D (16c/32t), `63.7 GB` RAM, NVIDIA GeForce RTX 5080 (`16 GB`, CUDA 13.5 / CuPy 14.3 in `2026.12-gpu`), Windows 11 Home, Docker Desktop WSL2 (VM cap ~`31–33.5 GB`), `2 TB` internal `C:\`, `4 TB` external `D:\` (`D:\wallaby_archive`). Host tools: git 2.55, Node v24.20.0, `python3.14` (uv), Docker CLI 29.10.2, PowerShell 5.1.
- **Docker volumes & `docker_data.vhdx`:** Never run `docker volume prune -a` or `docker system prune --volumes` — `wallaby_scratch` (`173.6 GB`) holds indexes, stamps, and in-progress long-read `.sra` files. Heavy file churn belongs on ext4 (`/work/reads`), not bind-mounted Windows 9p (`/wallaby/outputs/.reads`), to avoid NTFS/9p errors and `fastq-dump exit 3`. If `docker_data.vhdx` balloons after deleting scratch data, shrink it with `tools\shrink-docker-disk.ps1` (requires UAC).
- **`wsl --shutdown`:** Kills every running WSL2 distro and Docker container — check `wsl -l --running` first.
- **Kernel non-paged pool leak:** Grows ~`0.7–1 GB/h` under heavy Windows I/O and is only freed by rebooting Windows. `keep-going.ps1` auto-halts at `30 GB` and writes `outputs\queue\HALTED.txt`. After rebooting, delete `outputs\queue\HALTED.txt` and `outputs\.host\watchdog.pid` before restarting `keep-going.ps1`.
- **Rollie v2 coexistence:** Shares this PC (Python workers / local server on port `8000`). Leave its processes untouched.
- **Windows account lockout hazard:** Starting fresh Chromium/Edge automation profiles triggers blank-password tests in Windows (`net accounts` locks out after 10 failures in 10 min; incident on `2026-12-22`). Do not spin up new automated browser profiles without copying `Local State` from an existing profile; use existing browser panes instead.
- **PowerShell 5.1 & Git Bash quirks:** PS 5.1 strips embedded double quotes passed to native commands (use script files or single-quoted `@' ... '@ | python3.14 -`). Set `MSYS_NO_PATHCONV=1` in Git Bash for `/wallaby/...` paths. Never `tail -F` files appended by Windows processes. `data/ref_genomes/hiv/hiv1.gff` emits CRLF warnings in git.
- **Biosafety classifiers:** Public cancer-virology / HGT detection tasks mentioning HIV-1, viruses, or transposons can trigger automated false-positive refusals on some models; there is no wet-lab or enhancement component in this repo.

---

## 6. Open Items & Decisions Waiting for Owner

### Immediate operational watch items
1. **Batch 1 → batch 2 upgrade (`keep-going.ps1`):** Once `a1003b48f645` finishes batch 1 naturally, stop and restart `keep-going.ps1` so batch 2+ uses `--reads-dir /work/reads`, `--prune-master`, `stream.py` 3× slice retries, and `cli.py` 30-min telemetry tail. (Retries the 9 batch-1 transient failures once via `q_retry_*.toml`.)
2. **Add-ons live status (`watch_archive.ps1` & `run_longread_cohort.ps1`):** Restart both during idle/daytime sleep so `addons_status.json` updates automatically on every archive step and long-read transition (run `python3.14 tools\write_addons_status.py` for an immediate refresh).
3. **Long-read night resume & `wallaby_scratch` space:** Verify `SRR24181842` (`112.1 GB`) resumes at `23:00` and deletes its raw `.sra` after `longread-scan` writes `roi.bam` + `longread.json`. Watch `wallaby_scratch` (`173.6 GB`) and `C:\` free space (`722.5 GB`).
4. **Review `out_enriched` calls:** Triage the `297` new `Probable` calls added by `denovo-scan` / `rescan-archive` (`out_enriched/` currently has `307` C+P across `15/48` samples vs `15` in `out/`).
5. **External `D:\` archive capacity:** Monitor `D:\wallaby_archive` growth (~`1.6–2.0 GB`/genome vs `3,991 GB` free) and plan selective retention well before filling the 4 TB drive.

### Decisions waiting for owner approval
- **Git push / merge:** Whether to merge `rewrite-2026-12` into `master` and/or push to PUBLIC `origin` (`dformoso/wallaby`) — audit commits first.
- **`.wslconfig` memory:** Raising WSL2 Docker VM cap (e.g., to ~`52 GB` + `wsl --shutdown`/reboot) would allow more parallel alignment overlap.
- **Full Dfam/RefSeq expansion:** Growing the library past ~`17M` k-mers (where the RTX 5080 GPU gate wins 2–4× over CPU threads).
- **Deferred review:** The stopped `review-streaming-run` code review remains unrun.
