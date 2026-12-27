# HANDOVER: Wallaby

> **Snapshot:** `2026-12-27 ~12:40 (UTC+11)` · **Branch:** `rewrite-2026-12` (code HEAD `9e7b209` + this commit; `master` is at `28729d9`)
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
- **Daytime `07:00–23:00` local time:** Total pipeline downloads capped at **≤ 50 Mbps**. `tools/bandwidth-schedule.ps1` writes `outputs/.download_limit_kbps` (`1017` KB/s per `aria2c` process across 6 concurrent downloads, `~48.82` binary / `49.99` decimal Mbps), reloaded live without dropping connections.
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
- Keep all nav tabs top-level (no `More` dropdown); `Check` was removed from the top nav (reachable at `#/check` and from the bottom of `Methods`).
- Always show all screened library categories, core modalities (`Bulk WGS`, `Clonal`, `HiFi`, `ONT`, plus `WGA` when present), and all 5 contexts (`Mucosal`, `Oral`, `Inflamed`, `Intracellular`, `Other`), dimmed at `0` (`.chip.zero`).
- Keep reload flash-free (no `#prelude` table or theme flash before first paint) and `#/run` live updates in-place (no 3-second full-view reload blink).
- Keep removed clutter deleted: no cross-folder `Live Illumina →` / `Enriched →` links or `View: Enriched` pill in the Dataset row, no redundant failed-samples banner, no `Sort: checks/engine` toggle, no Overview `Excluded:` multi-map footer, no duplicate `Full breakdown` button or `Jump to` strip on `#/insertion`, no `Check` top-bar tab, and no internal dev/schema crumbs on `#/help`.
- Use plain-English QC labels: `Stray hits` (not `Noise`), `Background` / `Background species screen` (not `Sentinel`), and `Saved archives` (not `.wra.cram` extension clutter). Cap no-JS `prelude()` `donors_line()` to top 10 donors.

### Communication
- Concise, plain English, clickable `file:///` links with forward slashes.

---

## 1. Live Processes, Containers & URLs

Verified `2026-12-27 ~12:40 (UTC+11)`.

### Live web URLs (`wallaby-static`, `127.0.0.1:8770`, mounts `outputs -> /o`)
- `http://127.0.0.1:8770/` — redirects to `transposon_hgt_300/out/index.html`
- `http://127.0.0.1:8770/transposon_hgt_300/out/index.html` — Live Illumina cohort
- `http://127.0.0.1:8770/transposon_hgt_300/out_enriched/index.html` — Enriched cohort (Illumina + sentinel + de novo + MMseqs2 + v4 rescan + long-read; polls `../out/status.json` and `../out/addons_status.json`)

### Running Docker containers

| Container ID | Name | Image | Status / Ports | Purpose |
| --- | --- | --- | --- | --- |
| `a1003b48f645` | `wallaby-engine-run-8eab8711671b` | `dformoso/wallaby-engine:2026.12-gpu` | Up ~16 h (since `2026-12-26 20:40`) | Illumina batch 1 of `transposon_hgt_300` (`33` done, `9` failed, `6` reading of `48`; `handoff_batch2.ps1` waits for exit) |
| `bdbf9b0d8ca3` | `wallaby-static` | `dformoso/wallaby-engine:2026.12` | Up ~24 h · `127.0.0.1:8770->8770/tcp` | Read-only static HTTP server (`-m http.server 8770 --directory /o --bind 0.0.0.0`) |

### Running host PowerShell daemons

| Script / Role | PID | Started | PID File | Log File(s) | Exact Flags / Notes |
| --- | --- | --- | --- | --- | --- |
| `tools\keep-going.ps1` | `42704` (wrapper `41976`) | `2026-12-26 12:43:10` | `outputs\queue\keep-going.pid` | `outputs\queue\keep-going.log`, `outputs\queue\transposon_hgt_300.log` | Runs independently; Batch 1 legacy in-memory script. `outputs\queue\HALTED.txt` holds `SCHEDULED_RESTART_BATCH2:` sentinel so it exits cleanly after `a1003b48f645` finishes |
| `tools\handoff_batch2.ps1` | `22496` | `2026-12-27 18:33:46` | `outputs\queue\handoff-batch2.pid` | `outputs\queue\handoff-batch2.log` | Background daemon task (`IsDaemon: true`); watches PID `42704` + container `a1003b48f645` (poll 30 s); aborts if a real halt overwrites `HALTED.txt`; otherwise clears sentinel, runs `backfill_failed.py --target 4950 --prune-master`, and transitions in-process to `keep-going.ps1 -Run` with `-InFlight 12` (`.mmi` excluded from `Index.size_gb()`, archive `least=16, most=24`, starvation-free archive backfill in `Budget.reserve()`) |
| `tools\watch_archive.ps1` | `9088` | `2026-12-27 17:33:02` | `outputs\transposon_hgt_300\addons\watch-archive.pid` | `outputs\transposon_hgt_300\addons\watch-archive.log` | Background daemon task (`IsDaemon: true`); `-Watch -Threads 4` (`sync=600s`: refreshes `out_enriched/` whenever `out/results.json` is ≥10 min newer, plus on new `.wra.cram` archives; human-masked `wallaby_nt`, fixed `merge_addon_sidecars.py`, and `write_addons_status.py`) |
| `tools\bandwidth-schedule.ps1` | `16888` | `2026-12-27 11:20:45` | `outputs\queue\bandwidth-schedule.pid` | `outputs\queue\bandwidth-schedule.log` | Background daemon task (`IsDaemon: true`); `-Run -DayMbps 50 -Downloads 6 -StartHour 7 -EndHour 23 -PollSeconds 30` (current script: `outputs\.download_limit_kbps` = `1017` daytime) |
| `tools\run_longread_cohort.ps1` | `19092` | `2026-12-27 11:20:53` | `outputs\longread_addon\longread-runner.pid` | `outputs\longread_addon\longread-runner.log` | Background daemon task (`IsDaemon: true`); `-NightOnly -Threads 4` (current script with `write_addons_status.py` hook; sleeping `07:00–23:00`; partial `SRR24181842` `112.1 GB` SRA kept in `/work/longread_tmp/SRR24181842` for resume at `23:00`) |
| Docker Desktop keep-alive | `3476` | `2026-12-26 12:13:12` | — | — | Runs independently; keeps Docker Desktop alive (`while ($true) { Start-Sleep -Seconds 30 }`) |

Child processes spawned by `keep-going.ps1` (`42704`): `host-sampler.ps1` (PID `15800`), `disk-watchdog.ps1 -StopBelowGB 100` (PID `32384`, `outputs\.host\watchdog.pid`), `docker.exe compose` (`44452`) / `docker-compose.exe` (`35764`), and `dropcache_loop.sh` (`outputs/overnight/dropcache_loop.sh`).

**Stale leftover PID files (NOT active daemons):** `outputs\test-full.pid` (`8152`), `outputs\virus_wgs\finisher.pid` (`29172`).

> [!IMPORTANT]
> **In-memory script drift status (updated `2026-12-27 17:34`):**
> - **`watch_archive.ps1` (`9088`), `bandwidth-schedule.ps1` (`16888`), and `run_longread_cohort.ps1` (`19092`)** were restarted cleanly and are all running current code.
> - **`keep-going.ps1` (PID `42704`)** still runs pre-`09d5a2e` cached code for Batch 1 (`--reads-dir /wallaby/outputs/.reads`, no `--prune-master`). `tools\handoff_batch2.ps1` (PID `22496`) is armed with sentinel `outputs\queue\HALTED.txt = SCHEDULED_RESTART_BATCH2: ...` to transition automatically into fresh `keep-going.ps1 -Run` (`--reads-dir /work/reads`, `--prune-master`, `-InFlight 12`, `stream.py` 3× retries, `.mmi`-free `size_gb()`, archive `16..24` threads, archive backfill, and `timeline(now=...)`) once `a1003b48f645` exits naturally. **Do NOT delete `HALTED.txt` while it holds the sentinel unless also stopping `handoff_batch2.ps1`.**

---

## 2. Cohort, Archive, Results & Disk State

Verified `2026-12-27 ~12:40 (UTC+11)`.

### 5,000-WGS cohort layout
- **Active Illumina batch:** `48` runs in `datasets/transposon_hgt_300.toml` (`33` done, `9` failed on legacy Windows 9p, `6` reading).
- **Queued Illumina batches:** `4,902` runs across `197` files in `datasets/queue_te/` (`q_backfill_002.toml`, `te_002b_mucosal.toml`, `te_002c_retry.toml`, `te_003.toml`..`te_196.toml`). `te_003.toml`..`te_196.toml` (`4,850` runs) are evenly interleaved with `1–2` clonal/organoid (`314` total, round-robin by study) + `0–1` new mucosal/barrier (`86` total, round-robin by study) at the front of every 25-sample wave, preserving age-stratified bulk order.
- **Long-read cohort:** `50` runs (`13` HiFi, `37` ONT) in `datasets/addons/addon_longread.toml` (`0` finished so far; `SRR24181842` paused at `07:00`).
- **Backfill reserve pool:** `101` S3-verified deep WGS candidates in `datasets/backfill_reserve_metadata.json`. `tools/backfill_failed.py` retries transient-FS failures once via `q_retry_*.toml` before replacing permanently failed runs to maintain the `4,950` Illumina target.

### Reference & donor libraries
- **Human recipient:** `data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz` (cross-checked against T2T-CHM13v2.0 `hs1.fa.gz`, 0 shared 25-mers), `data/annotation/gencode.v50.genes_exons.gtf.gz`, `data/annotation/hg38.rmsk.te.bed.gz`, `data/annotation/hg38.cpgIslandExt.bed`.
- **Primary Illumina library:** `data/ref_genomes/screen_v3/` (`8,220` sequences: human viruses/phages, bacterial-only transposons, shared transposons RepeatMasker-gated, lab-vector decoys, 3 eukaryotic controls).
- **Offline add-on screens (`watch_archive.ps1`):** `sentinel-scan` (`data/ref_genomes/sentinel/sentinel_index.json`), `denovo-scan`, `MMseqs2 easy-search` (`data/mmseqs2_db/wallaby_nt` — **rebuilt human-masked** via `tools/build_mmseqs_db.py`: `19,639` RefSeq Viral records kept with `1,732` masked / `494,852 bp -> N` and `1` dropped `>50%`, `NC_022518.1` HERV-K113 redirected to `HUMAN_SELF|`, masked `screen_v3`/`screen_v4_addon` `donors.fa`, `HUMAN_SELF|chrM`, and `3,154` RepeatMasker exemplars across `1,057` subfamilies as `HUMAN_SELF|rmsk|*`), `rescan-archive` (`data/ref_genomes/screen_v4_addon/donors.fa`), then `wallaby rerank` → `outputs/transposon_hgt_300/out_enriched/`.

### Live results & archive snapshot
- **`outputs/transposon_hgt_300/out/results.json`** (`2026-12-27T01:37:06+00:00`, `33` done, `9` failed, `6` reading of `48`; `status.json` live): `27,599` transfers — `10` Confirmed, `5` Probable (`9/48` samples), `7,555` Possible, `20,029` Weak. `out/index.html` is `15.50 MB` (`code = 663,455 B`, written by Batch-1 container's cached pre-`000f1d5` `report.py`; resolves on Batch-2 handoff).
- **`outputs/transposon_hgt_300/out_enriched/results.json`** (`2026-12-27T00:27:19+00:00`, `33/48` done, `enriched: true`): **`27,881` transfers** — **`10` Confirmed, `73` Probable (`17/48` samples), `7,609` Possible, `20,189` Weak** (`0` `assembled_unknown`, `0` `NC_032111.1` *Alu*, `0` `NC_055235.1`, `0` `NC_022518.1` HERV-K113; down from `39,933` total / `297` Probable / `11,986` `assembled_unknown`).
  - **Bundle size:** `out_enriched/index.html` is `16.99 MB`, code **`631,060 / 640,000 B`** (`+8,940 B` headroom; saved `10,102 B` from `641,162 B` after CSS `;}` stripping, site-wide wording/clutter cleanup, and capping `prelude()` `donors_line()` to top 10 donors). `<style>` = `61,245 B`, `<script>` = `563,858 B`.
- **`D:\wallaby_archive`:** `6` `.wra.cram` archives (`9.88 GB` dec), `6/6` screened (`sentinel`: `6`, `denovo_total_sites`: `36,428`, **`denovo_foreign_loci`: `104`** down from `36,380`, `rescan_v4_loci`: `1,509`, `longread_calls`: `0`).
- **`outputs/transposon_hgt_300/out/addons_status.json`:** Fresh (`2026-12-27T12:21:34+11:00`, `watcher_running: true`, `longread.running: true`, `6` CRAMs, `9.9 / 4,001 GB`).

### Disk, memory & Docker volumes
- **`C:\`:** `716.0 GB` (`666.8 GiB`) free / `1,999.1 GB`
- **`D:\`:** `3,990.8 GB` (`3,716.7 GiB`) free / `4,000.7 GB`
- **Host RAM:** `28.3 GB` free / `63.7 GB`
- **Kernel non-paged pool:** `8.7 GB` (`keep-going.ps1` halts automatically at `30 GB`)
- **Windows lockout counter:** `BadPasswordCount = 0`
- **Docker volumes:** `wallaby_scratch` `173.6 GB` (holds indexes, stamps, and `/work/longread_tmp`), `wallaby_work` `785.6 MB`, `wallaby_pkgs` `6.8 MB`

---

## 3. Architecture, Codebase Map & Recent Milestones

### Repository layout
- `wallaby/` — Python engine (`cli.py`, `pipeline.py`, `stream.py`, `fetch.py`, `gate.py`, `gpu_gate.py`, `evidence.py`, `loci.py`, `rank.py`, `results.py`, `transposon.py`, `clonality.py`, `sentinel.py`, `denovo.py`, `report.py`).
- `wallaby/site/` — Single-page results UI compiled and minified by `wallaby/report.py` (`index.html`, `style.css`, `js/*.js`).
- `tools/` — Daemons & helpers (`keep-going.ps1`, `handoff_batch2.ps1`, `watch_archive.ps1`, `bandwidth-schedule.ps1`, `run_longread_cohort.ps1`, `build_mmseqs_db.py`, `write_addons_status.py`, `backfill_failed.py`, `host-sampler.ps1`, `disk-watchdog.ps1`, `shrink-docker-disk.ps1`, `backup-docker.ps1`, `page-units.mjs`, `make-index.ps1`, dataset/library builders).
- `tests/` — Engine and website test suites (`test_report.py`, `test_results.py`, `test_denovo.py`, `test_sentinel.py`, etc.).
- `datasets/` — Dataset TOMLs, BioSample metadata, `queue_te/`, `addons/addon_longread.toml`, `backfill_reserve_metadata.json`.
- `data/` — Reference genomes, donor libraries (`screen_v2/`, `screen_v3/`, `screen_v4_addon/`, `sentinel/`), GENCODE/RepeatMasker/CpG annotations, `mmseqs2_db/`.
- `docs/` — Technical docs (`assessment.md`, `gpu.md`, `human-reference.md`, `transposons.md`, `results-format.md`, `website-redo.md`) and `docs/handover/` (`08-website.md`, `memory/`, untracked `history/`).
- `workflows/`, `docker/*`, `dash/`, `notebooks/` — Original 2021 WDL/Cromwell pipeline kept for reference.
- `outputs/` (git-ignored) — Live results (`transposon_hgt_300/out/`, `out_enriched/`), prior runs (`virus_wgs/`, `overnight_screen/`), `longread_addon/`, `queue/`, `.host/`, `rescue_2026-12-23/` (verified snapshot + `verify.ps1`), `docker-backup/`.

### Recent commits on `rewrite-2026-12` (unpushed)
- `9e7b209` — Site-wide wording/clutter cleanup (removed `View: Enriched`, `Check` top tab, duplicate `Full breakdown`, Overview `Excluded:` footer, `Jump to` strip, Donors library fold, Methods dev crumbs; plain-English `Stray hits` / `Background` / `Saved archives`; capped no-JS prelude donors at top 10 → `631,060 / 640,000 B`).
- `76cc14b` — Human-masked `data/mmseqs2_db/wallaby_nt` (`1,732` RefSeq Viral records masked, `494,852 bp -> N`, `NC_022518.1` HERV → `HUMAN_SELF|`, `3,154` RepeatMasker exemplars, masked `donors.fa`), CSS `;}` stripping (`-756 B`), and `tools/handoff_batch2.ps1`.
- `f834079`..`806215e` — 14-round `/swarm` bug-hunt & fix loop: `148` verified bugs fixed (`3 P0, 54 P1, 91 P2`) across viz, math/estimation, pipeline, archive pruning, sidecar merge (`a0d9d9b` drops `assembled_unknown`), WCAG contrast, and 5k-sample scaling (`388 passed, 18 skipped`).
- `0101cab` — Removed combined `"Confirmed and probable"` toggle (multi-select keeps both selected) and synthesized missing add-on/assembled donors into `CONTIGS`.
- `43331c5` — Created `HANDOVER.md`, `AGENTS.md`, and `GEMINI.md`.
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
.\tools\handoff_batch2.ps1 -Status
.\tools\watch_archive.ps1 -Status
.\tools\bandwidth-schedule.ps1 -Status
.\tools\run_longread_cohort.ps1 -Status
docker ps --format "table {{.ID}}\t{{.Names}}\t{{.Image}}\t{{.Status}}\t{{.Ports}}"

# Stop commands (only when owner asks or at a safe batch/idle boundary)
.\tools\keep-going.ps1 -Stop
.\tools\handoff_batch2.ps1 -Stop
.\tools\watch_archive.ps1 -Stop
.\tools\bandwidth-schedule.ps1 -Stop
.\tools\run_longread_cohort.ps1 -Stop

# Exact restart commands (run as persistent/IsDaemon background tasks or in a dedicated shell;
# NEVER spawn via Start-Process inside a short-lived run_command — Windows Job Object kills children on exit)
powershell -NoProfile -ExecutionPolicy Bypass -File tools\keep-going.ps1 -Run -Dataset transposon_hgt_300 -QueueDir datasets\queue_te -Threads 32 -DiskGB 1000 -Downloads 6 -InFlight 8 -ArchiveMount D:\wallaby_archive -ArchiveDir /archive -StopWhenEmpty
powershell -NoProfile -ExecutionPolicy Bypass -File tools\watch_archive.ps1 -Watch -Threads 4
powershell -NoProfile -ExecutionPolicy Bypass -File tools\bandwidth-schedule.ps1 -Run -DayMbps 50 -Downloads 6 -StartHour 7 -EndHour 23 -PollSeconds 30
powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_longread_cohort.ps1 -NightOnly -Threads 4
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
Get-ChildItem wallaby\site\js\*.js, wallaby\site\app.js | ForEach-Object { node --check $_.FullName }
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
- **Windows Job Object daemon hazard:** Spawning a daemon via `Start-Process` inside a short-lived `run_command` tool call causes Windows Job Object cleanup to kill the child when that command exits. Always start daemons as `IsDaemon: true` background tasks or from a persistent shell.
- **Biosafety classifiers:** Public cancer-virology / HGT detection tasks mentioning HIV-1, viruses, or transposons can trigger automated false-positive refusals on some models; there is no wet-lab or enhancement component in this repo.

---

## 6. Open Items & Decisions Waiting for Owner

### Immediate operational watch items
1. **Automatic Batch 1 → Batch 2 upgrade (`handoff_batch2.ps1` PID `26684`):** Armed via `SCHEDULED_RESTART_BATCH2:` sentinel in `outputs\queue\HALTED.txt`; once `a1003b48f645` and PID `42704` exit, it runs `backfill_failed.py --target 4950 --prune-master` and transitions in-process to fresh `keep-going.ps1 -Run` (`/work/reads`, 3× slice retries).
2. **Long-read night resume & `wallaby_scratch` space:** Verify `SRR24181842` (`112.1 GB`) resumes at `23:00` and deletes its raw `.sra` after `longread-scan` writes `roi.bam` + `longread.json`. Watch `wallaby_scratch` and `C:\` free space.
3. **Review remaining `73` `out_enriched` `Probable` calls:** Human *Alu* (`NC_032111.1`), `NC_055235.1`, HERV-K113 (`NC_022518.1`), and `assembled_unknown` artifacts are cleared (`0` left); remaining calls are mostly 1–3-hit giant-virus/phage accessions plus recurring `V3|D90400.1` (`6` samples) and `ISMsm10_IS1380_unknown` (`3` samples).
4. **External `D:\` archive capacity:** Monitor `D:\wallaby_archive` growth (~`1.6–2.0 GB`/genome vs `3,991 GB` free) and plan selective retention well before filling the 4 TB drive.

### Decisions waiting for owner approval
- **Git push / merge:** Whether to merge `rewrite-2026-12` into `master` and/or push to PUBLIC `origin` (`dformoso/wallaby`) — audit commits first.
- **`.wslconfig` memory:** Raising WSL2 Docker VM cap (e.g., to ~`52 GB` + `wsl --shutdown`/reboot) would allow more parallel alignment overlap.
- **Full Dfam/RefSeq expansion:** Growing the library past ~`17M` k-mers (where the RTX 5080 GPU gate wins 2–4× over CPU threads).
- **Deferred review:** The stopped `review-streaming-run` code review remains unrun.
