# HANDOVER: Wallaby

> **Snapshot:** **ACTIVE Clonal+HiFi/ONT-only focus (`837` WGS+LR, `50GB` WSL2 + 2-slot `archive_sem` + Wallaby-only cgroup/GPU telemetry + Loop 9 & Option A `mmseqs2` images live on `7b9929f53f52`, `-InFlight 12 -DiskGB 750`, `full_24_7` bandwidth)** at `2026-12-31 ~16:48 (UTC+11)` · **Branch:** `rewrite-2026-12` (`master` is at `28729d9`, **NOT pushed**)
>
> **Maintenance rule:** Every agent working in this repository **must keep `HANDOVER.md` up to date** whenever starting or stopping daemons, changing schedules or resource limits, rebuilding live services, or receiving new standing instructions from the owner. Update the timestamp above, the process/PID tables in §1, and the cohort/disk counts in §2.

Wallaby finds lateral gene transfer (human viruses, phages, bacterial/non-human transposons, and lab-vector decoys integrated into human hg38) from paired-end short-read and long-read WGS. The 2021 WDL/Cromwell pipeline (`workflows/`) is retained for reference only; active work uses the Python engine (`wallaby/`, Docker images `dformoso/wallaby-engine:2026.12` and `:2026.12-gpu`) and single-file static website (`wallaby/site/`, `wallaby/report.py`).

---

## 0. Standing Instructions & Hard Rules (Read First)

### Git & privacy
- **Stay on `rewrite-2026-12`.** Running `git switch master` removes the entire rewrite from the working tree (it stays safe on the branch).
- **NEVER `git push`** without explicit owner approval. `origin` (`https://github.com/dformoso/wallaby.git`) is **PUBLIC** (`isPrivate: false`).
- **NEVER `git clean -fdx`.** `outputs/` is git-ignored and holds live results, logs, backups, and host telemetry.
- **Do not stage or commit** runtime/local files: `outputs/*`, `datasets/sample_metadata.json`, `datasets/lgt_ageing*`, `datasets/queue_lgt*`, `datasets/archive_5000_legacy/`, `datasets/transposon_hgt_300.toml`, `datasets/virus_wgs.toml`, `datasets/queue/`, `datasets/queue_te/`, `datasets/addons/`, `datasets/cohort_5000_*`, `datasets/te_cohort_metadata.json`, `datasets/backfill_reserve_metadata.json`, `data/mmseqs2_db/`, `data/ref_genomes/screen_v3/donors.gff`, `data/ref_genomes/screen_v4_addon/`, `data/ref_genomes/screen_v5/`, `data/ref_genomes/sentinel/`, `data/ref_genomes/sentinel_v2/`, or `docs/handover/history/`.

### Processes & shared PC
- **Do NOT stop, kill, or restart running Wallaby daemons or Docker containers** unless the owner asks (or at a safe batch boundary noted in §1).
- **NEVER kill processes by name** (`Stop-Process -Name python` or `-Name node`). The owner's other AI session (**Rollie v2**) and other desktop tools share this PC. Stop only processes you started, by exact PID.

### Bandwidth & schedule windows (owner-mandated)
- **Active mode (2026-12-31 afternoon):** `outputs\.bandwidth_mode` is **`full_24_7`** (`outputs/.download_limit_kbps` removed; owner-selected). Default `scheduled` mode (`07:00–22:00` 50 Mbps split across active downloads, `22:00–07:00` uncapped) remains available via the Run page toggle or `wallaby_control.py`.
- **Default `scheduled` mode (`07:00–22:00` local time):** Total pipeline downloads capped at **≤ 50 Mbps**, **split dynamically across active `reading` downloads** (`tools/bandwidth-schedule.ps1`, `15s` poll with 1-poll step-up confirmation; `tools/wallaby_control.py` matches this via `active_downloads_from_status()`). E.g. `2` active downloads get **`3051 KB/s` each (`~49.99 Mbps` total)** instead of idle-wasting `1017 KB/s`; falls back safely to `6` (`1017 KB/s`) if `status.json` is missing/stale (`>180s`). Reloaded live by `aria2c` without dropping partial `.sra` progress.
- **Nighttime `22:00–07:00` local time:** Uncapped full speed (`outputs/.download_limit_kbps` removed).
- **Single unified queue (`keep-going.ps1` → `wallaby run`):** The separate `run_longread_cohort.ps1` second queue was **retired on `2026-12-30`**. `wallaby/pipeline.py` now executes `hifi` and `ont` natively (`Run.process_longread`), automatically migrating any partial `.sra` from `/work/longread_tmp/<acc>/` (preserving the `65.4 GiB` `SRR24181842.sra` download byte-for-byte), reusing `.hifi.mmi`/`.ont.mmi`, serializing heavy `minimap2` with `archive_sem`, writing compact ROI BAMs to `D:\wallaby_archive\longread_roi`, and propagating `longread_summary` + `meth` directly into `results.py`/`ageing.py`.

### Cohort target & archive policy
- **Active study: `lgt_ageing` (ONE unified queue, `837` runs — Clonal + HiFi/ONT ONLY ahead of ALL bulk WGS as of `2026-12-31`):** `datasets/lgt_ageing_plan.json` (backup in `outputs/backups/clonal_lr_focus_20261231/`):
  - **Active `datasets/lgt_ageing.toml` (`115` runs):** `89` already-`done` runs reused + **`26` pending Clonal + HiFi/ONT runs (`0` unfinished bulk WGS!)** — starting with the `4` previously failed `PRJNA1206464` clonal runs (`SRR31902433`, `SRR31902368`, `SRR31902407`, `SRR31902420`), `2` HBV ONT controls (`SRR24181842` resumed at **`70.2/107.3 GB`**, `SRR24181843` resumed at **`53.3/120.9 GB`**), `2` GIAB 61y solid Revio HiFi (`SRR30646151`, `SRR30646149`), `4` oldest normal `PRJNA1108179` HiFi, and `14` remaining unfinished clonal runs.
  - **Waves 5–17 (`datasets/queue_lgt/lgt_005..017.toml`, `376` runs):** **100% Clonal + HiFi + ONT** (`0` bulk WGS).
  - **Waves 18–29 (`datasets/queue_lgt/lgt_018..029.toml`, `346` runs):** **100% deferred Bulk WGS** (barrier/mucosal/solid first → artery/blood/COVID last) — starts only after Clonal + HiFi/ONT prove consistent and finish.
  - **Memory, fallback, adaptive scheduler, 2-concurrent-CPU capacity & unified stage split (`2026-12-31`):** `wallaby/gpu_gate.py` chunked GPU upload + `free_all_blocks()` (eliminates `6.3 GiB` CuPy pinned RAM leak); `wallaby/scheduler.py` adaptive cgroup-aware `Budget` (reads live `anon + shmem` vs `memory.max - 4.5 GB` headroom, pauses 2nd admission for `30s` on `memory.events` `max`/`high` pressure bumps, self-calibrates per-stage `_observed_gb` peaks from solo runs, yields threads across queued peers including same-label `human-align`/`longread` (`16 + 16 = 32` co-queued, `28` solo), and includes `"longread"` in `ARCHIVE_JOB_KINDS` backfill); `wallaby/archive.py` keeps exact zero-loss `minimap2 -ax sr` (full-hg38 + real Tier-1 benchmark proved pure `strobealign` violates zero-loss & 2-pass `→ mm2` caps at `1.10–1.23×` CPU due to the `18%/63%` Pareto wall), keeps `compact_mem = memory_gb <= 48` (`mm2_k="150M"`, disk `feed_dir` so 2 concurrent archives fit safely at `~32–35 / 44 GiB`), decouples `very_low_mem = memory_gb <= 24` (`arch_most = threads - 4`, `mm2_t = granted` = `28` solo / `22` w/ scan / `16` w/ 2nd heavy job), and splits stages into **`human_align` (`human-align`) → `saving` (`save-cram`)** (returning `profile` rows for `#/run` **Time by step**); `wallaby/pipeline.py` propagates `human_align` profile, marks HiFi/ONT alignment as `longread` (`lr_least = max(4, threads // 2)` = `16` on 32-thread host, `lr_most = threads - 4`), splits `gate_sem` + `archive_sem` when `memory_gb > 24` and allows **`archive_sem = 2`** when `memory_gb >= 40`, plus automatic ENA fallback on `fastq-dump` segfault / exit 3, `on_start` waiting state, bounded `make_pool`, and mid-archive resume guard; `tools/keep-going.ps1` uses a `15 GB` host reserve on `>= 48 GB` hosts (`20 GB` otherwise) and runs **`-InFlight 12 -DiskGB 750`**; `wallaby/site/` drives top bar, `#/run` active bars/Gantt/Jobs, `#/sample` timeline, and `#/samples` badges from a single `STAGE_DEF`/`JOBS` table in `10-model.js` (`donor scan` → `human align` → `saving CRAM`, `long-read`, legacy `human + CRAM` alias).
- **Profile B conservative archiving:** Keep non-reference, discordant, soft-clipped, and unmapped pairs as `.wra.cram` + `.wra.json` + 1-kb `uint16` `.wra.depth.gz` coverage tracks on `D:\wallaby_archive` so offline re-screening and local-depth clonality checks work without re-downloading. Delete raw `.sra` files immediately after scanning.

### Shell, Python & Docker
- **Shell:** Windows 11 **PowerShell 5.1** (use `;`, not `&&` or `||`). Use single-quoted here-strings (`@' ... '@ | python3.14 -`) for inline Python so PowerShell 5.1 does not strip double quotes.
- **Host Python:** Always `python3.14` (standard library only; `python`/`python3` are Windows Store stubs).
- **Bioinformatics / engine / `pytest`:** Run inside Docker (`dformoso/wallaby-engine:2026.12` or `:2026.12-gpu`) with `-v C:/Users/gaming/programming/wallaby:/wallaby -w /wallaby -e PYTHONPATH=/wallaby`.

### Website & UI standing rules
- Single self-contained HTML bundle (`wallaby/report.py` + `wallaby/site/`). Hard code budget: **`PAGE_CODE_LIMIT = 720,000 B`** (enforced by `tests/test_report.py`; rebuilt in Loop 9: **`without_data = 712,289 / 720,000 B`**, **`+7,711 B` free**).
- **V4 Automated 2-Axis Classification (`meta.tier_schema = 6`, zero manual review, `rank.py` + `10-model.js`/`11-filter.js`/`20-ui.js`/`40-insertions.js`/`42-insertion.js`):**
  - **Axis 1 — Physical Evidence Grade (label- & noise-blind):** `P1` (`P1a` canonical TE/NHEJ or ≥2 LR; `P1b` single-molecule/other complete), `P2` (strong: both ends, ≥5f+≥2p, or 1-mol LR), `P3` (moderate: ≥3f/≥2s, 2s+1p, ≥5p, or verified asm), `P4` (low: sparse / `<35 bp` / `<5p`).
  - **Axis 2 — 6 MECE Final Verdicts (UI renamed from `Outcome` → `Verdict`; `Control` chip → `Decoy / Vector`; `Pass · P4 == 0` always):** `Pass`, `Sub-threshold`, `Ambiguous`, `Compartment`, `Decoy / Vector` (internal enum `"control"`), `Artifact` (multi-select `Verdict` chips + animated `.choice-sub` `Reason` row + 3-line plain-English hover popups for all 6 Verdicts, 4 Grades, and 26 Reasons; literal `UNIQUE = 2` molecule dedup, smooth conditional binomial `donor_absent`, log-space overflow-safe `binom_sf()`, persisted `donor_spans`/`max_dmatch`/`clipped_stats_all`, pooled `log10_e_cohort` + `coh_sig`, batch-scoped `index_hop_veto`, and `origin_tag` 7-class tooltip/CSV metadata).
  - **Default opening view:** **`Grade: All` + `Verdict: Pass`** (`disp=pass&ev=all`, `31` live calls: `16 P1 + 9 P2 + 6 P3`; `● Confirmatory P1–2` preset deleted; Ageing v2 stats stay strictly on `Pass · P1–P2`), with `Pass` → `Sub-threshold` fallback and read-only legacy `?tier=`/`?t5=`/`?weaker=1` translation inside `tidy()`. Legacy `AUTO_TIER5`/`legacyTier5` removed; `tier` `1..5` retained for backward compatibility.
- **Ageing v2 (`schema_version = 2`, `#/ageing`, alias `#/verdict`, `wallaby/ageing.py` + `41-ageing.js`):** visual-first 4-section layout (`1. Assay Ready & Funnel` → `2. Q-A: Rise with Age?` → `3. Q-B: Speed Up Ageing?` → `4. Full Audit & Transparency`), 4-node clickable Roadmap SVG, dual-question Q-A/Q-B hero card, 5-stage clickable filtering funnel SVG, biological-donor study age-coverage swimlane SVG, dual Age-70 & Age 60+ ceilings (Clonal vs HiFi, ONT 0 single-mol credit until duplex, 15%/50% cell-loss toggle), log-scale biological sufficiency ruler SVG, GENCODE v50 + gnomAD v4.1 (`LOEUF ≤ 0.35`, 3,140 genes) selection card (`k≥30` gate), Bulk WGS Clonal-Sweep lane, Q-A 7-method & Q-B 6-method scorecards, URL-hash-only filters (zero `localStorage`), synced `drawOverviewAge()` (`32-overview.js`) and `#m-ageing` (`49-help.js`).
- **Localhost run & bandwidth controls (`tools/wallaby_control.py`, `127.0.0.1:8771`) & 24h cross-restart `#/run` telemetry:** stdlib Python 3.14 loopback control server (`GET /api/control/status`, `POST /api/control/{pause,stop,resume,bandwidth}` with Host/Origin allowlist, PID+cmdline checks, persistent `outputs/.bandwidth_mode` `"scheduled"|"full_24_7"`) wired into `app.js` / `48-run.js`; `cli.py` + `48-run.js` preserve continuous 24h cross-restart telemetry (`run.history`).
- Donor deduplication & short labels (`tools/dedup_screen_v5.py` → `donor_aliases.json` + `donor_alias_offsets.json`, wired into `wallaby/results.py` `assemble()`/`rerank()` plus client-side `LIVE_DONOR_ALIASES` / `canonicalizeDocDonors()` in `10-model.js`): merges `176` exact/≥98% 25-mer duplicates (`28,487` → `28,311`, incl. `NC_001802.1` → `K03455.1` `HIV-1` with `+454 bp` `detail`/breakpoint offset shift) without touching live `donors.fa` or `scan_key`. `SHORT_DONOR_NAMES` + `dfamShortLabel` + virology abbreviations keep rotated matrix headers `<= 14` chars (full names/accessions on hover and searchable).
- Wave 2+ OOM & download resilience (active on live container `d998dd48bd72`): `wallaby/pipeline.py` shares one `heavy_sem` across `gate_sem` and `archive_sem` when `donor_bases > 40 Mb`, adds `+3.5 GB` `scan_memory_gb` headroom, and retries transient download (`3×`, releasing the download slot) and OOM/SIGKILL/pipe-death scan errors (`3×`, keeping reads until final failure); `wallaby/archive.py` reserves `min(16, budget.memory_gb)`; `wallaby/fetch.py` wraps `aria2c` in an `8×` resume-retry loop (`15s` linear backoff capped at `120s`, connection step-down `max_conn=2` at `attempt>=2` and `1` at `>=4`, zero lost bytes via `.aria2`) and downloads ENA paired FASTQ mates sequentially; `tools/keep-going.ps1` sets `memBudget` to `dockerCapGB - 4` (no WSL2 RAM double-counting) and calls `tools/replace_failed_lgt.py` after rounds with failed samples (protects clonal/HiFi/ONT & Wave 0/baseline controls, swaps exhausted non-protected bulk runs from `datasets/queue_lgt_phase2/`, retries promptly when `needs_retry` is true).
- **`#/samples`:** Displays ALL planned + processed rows in exact processing order (`#`, `Wave` badge, Status filter bar `All/Processed/Running/Queued/Failed`), with processed (`done`) rows outlined in green (`tr.processed-row`).
- **`#/run`:** Gantt bars and live **Dataset progress** bars display percentage (`0%–100%`) directly on each bar, with SRR / sample ID shown strictly on hover.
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

**ACTIVE (50GB WSL2, Clonal+HiFi/ONT-first queue, rebuilt `mmseqs2 20.ae60e` GPU image `6685fcde49d5` live on `7b9929f53f52`, 2-slot `archive_sem` + adaptive cgroup-aware `Budget` + Wallaby-only cgroup/GPU telemetry, `-InFlight 12 -DiskGB 750`, `full_24_7` bandwidth)** (`2026-12-31 ~16:48 UTC+11`).
- **Docker containers (`2` running):**
  - `7b9929f53f52` — `wallaby-engine-run-aa85e20e614e` (rebuilt `dformoso/wallaby-engine:2026.12-gpu` `6685fcde49d5` w/ **`mmseqs2 20.ae60e`**, Option A `L9-2`+`L9-3`+cancel-safety + Loop 9 `L9-1`/`L9-4`–`L9-17`; `threads=32`, **`memory_gb=42`**, **container limit `44g`** [`47,244,640,256` B], **`in_flight=12`**, **`disk_gb=750`**, **`94 done`**, `oom=0`/`oom_kill=0`; rolled over via `SIGKILL` preserving all ~408 GB `.sra` downloads: `SRR24181842` 100G, `SRR24181843` 113G, `SRR30646151` 37G, `SRR30646149` 38G, `SRR29147642` 36G jumped straight to `waiting for long-read slot`, `SRR29147672` resumed at `94.6%`, `SRR31902420` resumed in `human_align`)
  - `bdbf9b0d8ca3` — `wallaby-static` (`127.0.0.1:8770->8770/tcp`, `HTTP 200`)
- **Host daemons (`3` active + `wallaby_control.py` + Docker Desktop keep-alive):**
  - `wallaby_control.py` (`127.0.0.1:8771`): PID **`31720`** (uv launcher `17048`; `ok: true`, exact 3-daemon `DAEMON_SPECS`, dynamic cap, `-InFlight 12 -DiskGB 750`)
  - `keep-going.ps1`: PID **`29964`** (`-InFlight 12 -DiskGB 750`, `hostReserve=15`, sole queue runner: `lgt_005..029.toml`)
  - `watch_archive.ps1`: PID **`16812`** (Loop 7 `8g` light caps active)
  - `bandwidth-schedule.ps1`: PID **`22652`** (`full_24_7` active, `15s` poll)
- **State flags:** `outputs\.paused`, `outputs\.stopped` & `outputs\queue\HALTED.txt` cleared; **`outputs\.bandwidth_mode = full_24_7`** (`limit_kbps = null`, owner-selected).
- **`.wslconfig` active (`50GB` WSL2):** `MemTotal = 52,623,499,264` (**`49.01 GiB`**, `memory=50GB` + `autoMemoryReclaim=gradual` verified live); `keep-going.ps1` `host_cap=46`, `pool_gb=2`, `memory_gb=42`, `container limit 44g`; Wallaby-only telemetry verified (`cpu 0.1–0.4%` vs `host_cpu 9–15%`, `memory_gb 3.51 GB` matching `docker stats 3.34 GiB` vs `host_memory_gb 27.09 GB`, `gpu 0%` / `VRAM 0 GB` idle, `oom_kill=0`).

### Live web URLs
- `http://127.0.0.1:8770/lgt_ageing/out/index.html` — `lgt_ageing` report (V4 `tier_schema=6` + Loops 1–9 + `U1`–`U11`; **`without_data = 712,289 / 720,000 B`**, **`+7,711 B` free**)
- `http://127.0.0.1:8770/lgt_ageing/out_enriched/index.html` — Enriched report (V4 `tier_schema=6` + Loops 1–9 + `U1`–`U11`; **`without_data = 712,289 / 720,000 B`**, **`+7,711 B` free**; shows `Offline-enriched snapshot` + `Open live report →`)
- `http://127.0.0.1:8771/api/control/status` — Localhost-only run/bandwidth control server (`tools/wallaby_control.py`)

> [!NOTE]
> **Loop 1 (`602e2a7`, `50b1a24`, `4fb0f18`), Loop 2 (`525047b`, `b3e5c79`), V4 2-Axis (`3ed756f`), filter bar (`cfdca01`), Loop 3 (`9e6e318`), Loop 4 + `U1`–`U8` (`8fa9ef0`), Loop 5 + `U9` (`4eb90c0`), rebalance (`b3377ce`, `d90b7eb`), and Loop 6 + `U10` landed locally:**
> - **Loop 9 Option A (`L9-2` + `L9-3` + `mmseqs2` Docker rebuild + `process_longread` cancel-safety):**
>   - **Rebuilt Docker images with `mmseqs2 20.ae60e` (`181` locked packages in `docker/engine/environment.lock`):** `dformoso/wallaby-engine:2026.12` (`d8ac1feb99ba`, `3.02 GB`) and `dformoso/wallaby-engine:2026.12-gpu` (`6685fcde49d5`, `3.75 GB`, CuPy 14.3.0 / CUDA 13.5, RTX 5080 smoke-tested).
>   - **`L9-2` (`longread.py`, `pipeline.py`, `cli.py`, `results.py`, `merge_addon_sidecars.py`):** `_classify_lr_inserts()` passes cgroup-aware `--split-memory-limit` (`_mmseqs_split_mem()`: `min(10G, max(1G, floor(cgroup_gb - 2)))`, `WALLABY_MMSEQS_SPLIT_MEM` override; empirically verified `rc=0` / `8.84 GiB` peak RSS on real `762 MB` `wallaby_nt_v2`, `timeout=1800`) and raises explicit `RuntimeError` loudly on missing `mmseqs`, non-zero exit, missing TSV, timeout, or `OSError` (preventing silent `done` stamps / `.sra` deletion on OOM); `process_longread()` preserves `by_transfer`/`calls`, atomically emits `longread.json` to `scratch/result/` and `<out_root>/addons/<sample>/`, wires `--mei-truth-bed` / `WALLABY_MEI_TRUTH_BED` end-to-end (`cli.py`, `pipeline.py`), attaches `longread_by_transfer` in `results.assemble()`, and **preserves downloaded `.sra` reads on `CancelledError`/`BaseException`** (deleting reads only on normal completion or permanent `Exception` failure).
>   - **`L9-3` (`longread.py`):** `_find_sa_insertions()` bridges `1–2` intervening segments; `build_align_cmd()` adds `-M 0.8` alongside `--secondary=no` so `minimap2` retains `host_L - insert(50–80%) - host_R` chains as `flag=2048, MAPQ=60` on both `map-hifi` and `map-ont`; `call_insertions_from_bam()` scans primary, `flag=2048` supplementary (`MAPQ>=min_mapq`), and high-identity `flag=256` secondary CIGAR-`I` records (`flanks>=max(500,min_flank_bp)`, flank edit rate `<=12%` HiFi / `<=15%` ONT) with per-read locus dedup and primary-only Q20 throughput accounting. Verified on rebuilt `:2026.12`: **`183 passed, 1 skipped, 0 failed`** across 7 suites (`test_longread`, `test_unified_queue`, `test_pipeline`, `test_cli_addons`, `test_results`, `test_report`, `test_ageing`).
> - **Loop 9 (`L9-1`, `L9-4`–`L9-15`, `L9-17`; `L9-2`/`L9-3` held for owner approval):**
>   - **Byte-budget recovery (`L9-1`):** Added `sLine`/`sAxis`/`sRect`/`sText`/`sNum`/`pNote`/`sMuted` + automatic `<button type="button">` in `00-core.js`, `joinDot`/`sampleArms` in `10-model.js`, `depthCol` in `20-ui.js`, deduplicated `genomeStrip` (`30-charts.js`) & `mD` (`49-help.js`), and compressed `style.css` (`--b1`/`--b2`, grouped `29×` `tabular-nums`, zero-conflict rule merges) — lowering `without_data` from `717,116 B` to **`712,289 / 720,000 B` (`+7,711 B` free)** even after all Loop 9 UI additions.
>   - **Backend, offline add-ons & downloads (`L9-4`, `L9-8`, `L9-9`, `L9-10`, `L9-11`, `L9-17`):** Fixed `sentinel.scan_cram_unmapped` to require `rec.is_unmapped`, parse `.crai` to sample evenly strided `refId=-1` `*` CRAM v3 containers (80% budget, bypassing htslib's single-slice `fetch("*")` quirk), and read populated `.crai` `refId` chromosomes when `get_index_statistics()` returns zeros (`checked == 50,000` verified on 5 live `.wra.cram`s) (`L9-4`); wired `clonality.annotate_transfer_vaf(..., min_ref_depth=8)` into `results.py`/`cli.py rerank --archive-dir`/`watch_archive.ps1` (`L9-8`); added period 3–12 tandem-repeat satellite filter, per-flank `>=80%` non-N check, and longer-unmerged stub fix in `denovo.py` & `merge_addon_sidecars.py` (`L9-9`); cached `datasets/sample_metadata.json` once per `Run` (`L9-10`); wired `_on_lr_call` `"longread"` progress %, phase-gated ENA fallback strictly to `phase == "align"`, and added `cancelled`/`worker_active` `threading.Event` cleanup guards in `pipeline.py` (`L9-11`); trimmed `fetch.py` `download_sra` `-x 16 -s 64` → `-x 6 -s 24` + `--disable-ipv6=true` (`L9-17`). *(Note: run offline `sentinel-scan` / `merge_addon_sidecars` / `rerank --archive-dir` refresh after active `SRR24181842` finishes to populate `L9-4`/`L9-8`/`L9-9` across existing CRAMs.)*
>   - **UI, WCAG AA, mobile & clarity (`L9-5`, `L9-6`, `L9-7`, `L9-12`, `L9-13`, `L9-14`, `L9-15`):** Unified WGS+LR cohort labels across top bar & `#/run` (`L9-5`); raised `.ds-prog-track` contrast to WCAG AAA (`opacity:.3`, dropped `text-shadow`) + added `.ds-prog-track.ind` for active no-`pct` `longread` (`L9-6`); unified `#/samples` `isQ` partition so `Processed + Running + Queued + Failed === All` and `Running` chip matches `?status=running` rows (`L9-7`); fixed `32-overview.js` `betterT()` `EV_RANK` tie-break (`L9-12`); synced Gantt bar `%` with `liveStages` and suppressed colliding `"100%"` on rows with a live job (`L9-13`); added `390px` `.choice` fade mask, unclipped `<=480px` `.tabs a` (`12px`/`3px`), `#/run` `Wallaby RAM`/`Gate GPU`/`Gate VRAM`/`WSL2 VM`/`RAM budget`/`Scan threads (adaptive)` + `full_24_7` cap-line hiding (`L9-14`); synced `STAGE_DEF`, `liveStageLine`, `target BAMs`, `#/methods`, and `GLOSSARY` (`L9-15`). Verified: `248 passed, 18 skipped, 0 failed` across 11 Docker `:ro` pytest suites, `page-units.mjs` pass, `check-pack.mjs` `0` mismatches, PS 5.1 AST OK, headless Chrome QA (`1440`+`390`, dark+light).
> - **Loop 8 (`L8-1`–`L8-17`):** Zero-copy read-only `np.memmap` in `gate.py` + `archive.py` `mm2_k="250M"`, `sort_mem="256M"`, `max_dec=6` (eliminating `6.44 GB` startup anon spike & reclaiming `~5–6 GiB` inside `35g`, takes effect next rollover) (`L8-1`); chimeric vector `is_vector` fix dropping the 2 live `Pass` vector leaks (`AXIN1` `SRR592257`, `PGK1` `SRR2075844`/`SRR2086429`; `0` FPs on `29/31`) (`L8-2`); `cross_study_poly` `sample_hard_blocked` (`48 → 0` `by_sample` leaks) (`L8-3`); `study_joins` indexing all resolved points + `inst=""` fallback (`L8-4`); `_KNOWN_LTR_EDGES` polarity & inward bounds (keeps real proviruses `P1a`, rejects 4 internal PPT breaks) (`L8-5`); `Space.hold()` / `fetch.run()` / `cli.py` cancellation & lock hardening (`L8-6`); `dom()` + `viewTitle()` + static `{ class }` hoist + `.overview-head,.overview-tools` CSS (`-1,404 B`) (`L8-7`); `390px` search dropdown fix + `#/search` alias + `chr1` match (`L8-8`), `390px` Ageing narrow forest plot + wrapped `Cell-loss`/Reason chips (`L8-9`), `390px` Reads `.rcount`/`.ev-bal` + `11px` `.te-diagram` (`L8-10`); stale `?reason=` clear on `Pass` (`L8-11`); watchlist sort pinning + `Watching N` pill (`L8-12`); `P1a`/`P1b` `EV_DEF`, `Cohort E`, pileup tooltip, SVG `:focus-visible` + keyboard `×N`, Overview/Search/Ageing/Run/CSV/BED clarity (`L8-13`–`L8-16`; CSV `fit_only_here` & hover-only SRRs preserved); `stream`/`pack`/`wallaby_control`/`merge_addon_sidecars`/`write_addons_status` hygiene (`L8-17`). Verified: `377 passed, 18 skipped` across 14 Docker `:ro` pytest suites, `page-units.mjs` pass, `check-pack.mjs` `0` mismatches (`3,706` transfers / `41,327` loci), `without_data = 714,396 / 720,000 B` (`5,604 B` free), Playwright QA `ok: true` (`1,200` pages), `@adversary-2` `VERDICT: PASS`. *(Minor Loop 9 P2 nit: guard `32-overview.js:230` `betterT()` fragment tie-break by `EV_RANK` equality.)*
> - **Options 1 + 2 + 3 live (`d4ab12e`, `.wslconfig` `memory=40GB`):** GPU/RAM swarm confirmed RTX 5080 (`sm_120`, `11.74 GiB` free VRAM) is already doing the only high-ROI GPU job (`GpuGate`, `77/79` scans), while CPU `minimap2 -ax sr` archiving dominated `80–84%` of active time under `low_mem`. Raised `.wslconfig` `26GB → 40GB` (`39.17 GiB` live, `memory_gb=33`, `35g` container limit — exits `low_mem`, Phase 1 `30.8d → 23.8d`); freed `6.44 GB` host `donor.sieve`/`donor.table` after GPU upload (`wallaby/gate.py`), split `heavy_sem` into independent `gate_sem` + `archive_sem` when `budget.memory_gb > 24` (`wallaby/pipeline.py`), capped `arch_most = 24` (`mm2_t = 20`) leaving `8` threads free (`wallaby/archive.py`), hoisted/fused `@njit(cache=True)` 1-kb depth counting into single-pass `_nb_filter_chunk_depth` (`562 MB/s`, `12×` faster warm init) (`30.8d → 20.4d scheduled / 19.5d full_24_7`); upgraded `run_longread_cohort.ps1` + `wallaby_control.py` to `-Threads 10`, overlapping `aria2c` DL (`N+1`) with `longread-scan` (`N`) + `22 GiB` engine RSS RAM gate (`runs=168` AML-free active). Verified: `211 passed, 1 skipped` Docker `:ro` pytest, PS 5.1 AST `0` errors, `@adversary-2` `VERDICT: PASS`.
> - **Loop 7 (`L7-1`–`L7-15`, `6c8d944`):** Hardened `replace_failed_lgt.py` reserve filtering to `154` clean primary bulk runs (`L7-1`); fixed long-read `neg_ctrl_k` 2× double-count and `_local_bam_depth()` SA-split read exclusion while keeping `depth >= 12` (`L7-2`); added per-chrom `max_dmatch_by_chrom` (`L7-3`); fixed MMseqs2 reverse-strand (`qstart > qend`) orientation & L/R donor swap in `denovo.py`/`longread.py` (`L7-4`); fixed `clonality.is_archive_cram()` nested `filter.reasons` lookup (`L7-5`); prioritized `"vector"` first in `sentinel.py` (`1,964/1,964` `lab_vector` contigs) (`L7-6`); added bounded `$finalStuck <= 6` retry guard in `keep-going.ps1` + `8g` cap for lightweight `sentinel`/`rerank` in `watch_archive.ps1` (`L7-7`); reclaimed `-2,575 B` via `213` `h("tag.cls")` shorthands, `choiceRow()` in `20-ui.js`, exact `TWO_CHAR` `_JS_OP_GUARD`, word-boundary `}\nelse`, and HTML trim (`L7-8`); added `sensitivity_only` role + `#/ageing` Section 4 `ageSensCard` + Section 2 pointer (`L7-9`); fixed `donorTrack()` spliced `E1^E4` overlap, `E6`/`E7` left fallback, and dynamic `left` gutter for `5,346×` (`L7-10`); gated `../out/` link on `isHttp` + normalized `shortDonorAge` (`L7-11`); improved `#/quality/<name>`, `sentinelBlock`, `Non-pass` tooltip, `#/donors`, `#/genes`, `#/methods` + `GLOSSARY` (`TSD`/`NUMT`/`Kitome`) (`L7-12`, `L7-13`); indexed `results.py` `rerank()` + lazy `moreFilters` + 5 safe sibling CSS merges (`-444 B`) (`L7-14`); removed dead `EV_GRADES`/`ORIGIN_ORDER`/`LAST_JOB` and consolidated `free_gb()` in `stages.py` (`L7-15`). Verified: `302 passed, 2 skipped` across 14 Docker pytest suites, `page-units.mjs` pass, `check-pack.mjs` `0` mismatches, PS 5.1 AST `0` errors, `without_data = 712,342 / 720,000 B` (`7,658 B` free), Playwright QA `ok: true`, `@adversary-2` `VERDICT: PASS`.
> - **Context-pill removal (`U11`, `bead015`):** Removed inconsistent second barrier/context pills (`Oral`, `Mucosal`, `Inflamed`, `Intracellular`) across `#/samples`, `#/sample`, `#/reads`, and Overview, deleted `sampleContextTag()` and `.dtag.ctx-mucosal`/`.ctx-infect`, and dropped `Context:` from `sampleDonorFacts()` (`Tissue context` filter chips remain intact; `without_data = 711,761 / 720,000 B`, **`+8,239 B` free**, `-801 B`).
> - **Loop 6 (`L6-1`–`L6-15`, Option A + `PRJNA1008626` HiFi) + `U10` (`2183a9b`):**
>   - **Engine, archive OOM & queue safety (`L6-1`–`L6-4`, `L6-15`):** Capped `mm2_t <= 14`, `-K 150M`, `sort -m 256M`, NVMe `archive_tmp/<name>/feed`, and `<= 6` decoders when `budget.memory_gb <= 24` + startup `prune_stale_archive_tmp()` (`wallaby/archive.py`, `pipeline.py`; takes effect next container rollover; deleted live `2.2G` orphan `/work/archive_tmp/SRR29413855`) (`L6-1`); dropped `30/30` `PRJNA1480032` De novo AML ONT runs and replaced with `23` clean aged `>= 5 GB` unique-BioSample runs (`+13 PRJNA636606`, `+2 PRJNA1376494`, `+4 PRJNA284338`, `+3 PRJNA629858` `CTRL-54`, `+1 PRJNA1008626` HiFi → `168` LR / `835` plan rows; `addons_status.json` refreshed; `merge_addon_sidecars.py:132` default → `outputs/lgt_longread`) (`L6-2`, `L6-15`); moved `longread_summaries` after `_apply_cohort_plan` (promoting matching `queued` rows → `"done"`), excluded queued `Wave LR-*` rows from WGS `meta["finished"]`, and backfilled `disease_arm`/`donor_id` (`L6-3`, `L6-9`); excluded `queue_lgt/*.toml` collisions, `*evicted*` reserves, and unaged/non-bulk/non-clean candidates in `replace_failed_lgt.py` + atomic `lgt_ageing_plan.json` sync (`L6-4`).
>   - **Ageing v2 & donor IDs (`L6-7`–`L6-8`):** Quarantined non-normal `disease_arm` (`post_chemo`, `uLMS`, `CAH`, `AD`, `PD`) out of primary healthy-ageing `kpis`, `paired_strata`, `locus_selection`, `funnel`, and `by_modality` into `ageing["sensitivity"]` (historical fixtures without `disease_arm` remain `"normal"`); added `^(ID\d+|7669)-`, `PD donor\s*-?\d+`, and `CTRL-\d+` parsing in `biological_donor_id()` (`0` cross-study collisions across `835` rows) + explicit `donor_id` backfill.
>   - **UI, `#/run`, denominators, V4 polish & `U10` (`L6-5`–`L6-6`, `L6-9`–`L6-14`, `U10`):** Sorted active/failed `#/run` progress bars before `done` as clickable `<a>` links with no fabricated `83%` (`L6-5`); added `isLrSample()` to split SR (`667`) vs LR (`168`) denominators & `cohortPaceBlock` ETAs + fixed `.order-note` (`L6-6`); surfaced `Arm: post-chemo` in `sampleDonorFacts`/`liveJobTipLines` + `CONF_L.disease_arm` (`L6-9`); collision-free `drawAxis()` at `390px` (`L6-10`); `td .dtag { white-space: nowrap }` & focusable `.study-badge` (`L6-11`); fixed final 4 V4 `tierInfo()` leaks + stripped `" years"` in `liveSampleMeta` (`L6-12`); `out_enriched` snapshot hint + `"Open live report →"` (`../out/`) + processed `Background: 18/75` denominator + `"reagent-kit DNA (kitome)"` tooltip (`L6-13`); Methods/Ageing copy polish (`L6-14`); **`U10`:** modality pills for ALL 5 types on `#/samples`, `#/sample`, and `#/reads` (`Bulk WGS` muted, `Clonal` green, `HiFi` blue, `ONT` violet `.ctx-ont`, `WGA` amber), Overview call rows kept clean, redundant `Modality:` text dropped from `sampleDonorFacts({ showMod: false })`. Verified: `154 passed, 2 skipped` across 6 Docker `pytest` suites, `page-units.mjs` pass, `check-pack.mjs` `0` mismatches, `without_data = 712,562 / 720,000 B` (`7,438 B` free), headless Chrome QA `ok: true` (`0` problems, `0` JS errors, `0` wrapped pills, `0` `390px` overlaps), `@adversary-2` `VERDICT: PASS`. *(2 minor P2 Loop 7 follow-ups noted: raw `tissue`/`disease`/`sample_title` guards in `replace_failed_lgt.py:_reserve_meta_ok()`, and gating `../out/` link on `isHttp` for standalone `file://` snapshots.)*
> - **Loop 5 (`L5-1` Option B .. `L5-14`) + `U9` (`U9a`–`U9d`):**
>   - **Minifier & budget recovery (`L5-1` Option B, `L5-14`):** `report.py` adds `+-*/%!~^{}` to `_JS_COMPACT_PUNCT`, drops `;}` / `) {` guard, collapses `\n` after `;,{[(` inside code, compacts CSS `0.x -> .x`, and adds `choiceRow`/`famInfo` helpers — reclaiming **`+10.4 KB`** (`717,709 → 708,854 / 720,000 B`, **`+11,146 B` free**).
>   - **Engine, archive & ops fixes (`L5-2`–`L5-5`, `L5-11`):** Fixed Numba multi-chunk `@SQ` header split dropping chromosomes in `.wra.depth.gz` (`L5-2`); `pipeline.scan()` runs `detect_uniform_5p_clip` once when `settings.trim` and forwards `auto_trim` to `archive_sample` (`L5-3`); broadened `best_join` `proven_splits` guard (`L5-4`); `_is_pass_p12(tr)` (`coh_sig is not False`) in `ageing.py` Method B2 & `human_te_control`, plus full `budget.memory_gb` reserve when `<= 20` (`L5-5`); lazy `Resolve-RunSource` HEAD probes in `run_longread_cohort.ps1` (`L5-11`).
>   - **UI, tooltip accuracy, mobile & `U9` (`L5-6`–`L5-10`, `L5-12`–`L5-13`, `U9a`–`U9d`):** `#2871`/`#1368` `ERV1-N5 (Danio)` & `"crossing pairs (positions not stored)"` when `hybrid=0` (`L5-6`); fixed all 7 factual tooltip/Methods mismatches vs `rank.py` (`L5-7`); fixed `390px` `.choice-sub > .choice > .label` border/scroll collision (`L5-8`), `showTip()` stale `left`/`top` reflow & `100vw - 16px` clamp (`L5-9`), `evTag`/`13-checks.js` floor `6`/`vector_terminus`/residual `Sentinel`/`Confirmatory`/`Pos. ctrl` (`L5-10`), `.chip.zero` `tabindex="0"` (`L5-12`), dropped stale `Default: Pass` banner + `"Count" → "Verdict"` + HiFi `"~6.6 eff. cells"` (`L5-13`); **`U9`:** `scan N%` (parsing `"X of Y slices decoded"` live + Python `_progress_pct`) & monotonic `archive N%` (`92*(0.75*consumed+0.25*decoded)/total` + `best_pct`, activates next cycle), multi-line modality/group/age/study/wave hover pop-ups on top bar & `#/run`, and `#/samples` long-read clarity note (`addonsOf()` + `prevLr` refresh). Verified: `302 passed, 18 skipped, 0 failed` (full Loop 5) + `103 passed, 1 skipped` final re-check, `page-units.mjs` pass, `check-pack.mjs` `0` mismatches, `wallabyCheck({ most: 1200 })` `ok: true` (`0` problems), `@adversary-2` `VERDICT: PASS`.
> - **Loop 4 (`L4-1`..`L4-14`) + UX/Reads/Archiving (`U1`..`U8`, `U7a`/`U7b`):**
>   - **Long-read & ops fixes:** Fixed PS 5.1 `[math]::Max` `Int32` overflow skipping `112/115` runs (`[long]1048576`, `try/catch/finally`, S3 `Content-Length`, `>=99%` non-sparse `stat` check, startup orphan `wallaby-lr-*` pruning; `L4-1`); restricted `minimap2 -y` to `is_bam` only (`--defline-seq`/`--defline-qual` for `.sra`, UUID `tmp_mmi` cleanup, `align_long_reads` inside `try/finally`; `L4-2`); PID-suffixed atomic JSON writes + `.aria2` & `st_blocks` sparse guards + 1-shot VDB redownload retry (`SRR31902433`) + uncached empty `source_of` + `"alone": 0` (`L4-4`); named `wallaby-archive-mmseqs2-$PID` + control regexes + inter-stage pause/stop gates + `Clean-StaleReads` for removed accessions (`L4-5`); `transposon.py` virus TE guard (`15 → 7`, 8 FPs removed) & `is630` → `bacterial IS` (`L4-6`).
>   - **Archiving speedup (`U7a` + `U7b`, `wallaby/archive.py`, activates next batch):** Auto-detects uniform 5' soft-clips (`>=6 bp`, `>=60%` within `M±2` on R1/R2 true 5' end, recorded as `auto_trim_front` in `.wra.json`) to prevent `99.94%` pair retention (`SRR297368*`); lowered `CRAM_LEVEL = "7" → "2"`; fused single-pass `samtools sort -O cram,version=3.1,level=2 --write-index` (verified in `dformoso/wallaby-engine:2026.12`, fallback intact); `-K 500M`, `arch_most = min(30, threads)`, `mm2_t = max(4, granted - 4)`, feed workers `max(2, min(12, granted // 2))`.
>   - **UX, clarity, WCAG & Reads (`U1`–`U6`, `U8`, `L4-3`, `L4-7`..`L4-14`):** `"spanning pair"` → `"non-split hybrid pair"` (`U1`); deleted `● Confirmatory P1–2` preset & CSS (`U2`); renamed `Outcome` → **`Verdict`**, `Control` → **`Decoy / Vector`**, clarified `Pos. ctrl` tooltips (`U3`); default **`Grade: All` + `Verdict: Pass`** (`31` live calls; Ageing v2 kept on `Pass · P1–P2`) + multi-select `Verdict` (`U4`); animated `180ms` `.choice-sub` `Reason` row (`U5`); 3-line plain-English hover popups for all `6` Verdicts, `4` Grades, `26` Reasons (`U6`); `keep_reads()` retains `detail` for `Pass (P1–P3)` + Clonal `Ambiguous` and `drawSketch()` renders proportional Chimeric/Crossing bars (`#2871`, `U8`); sample-filtered `drawCohortDonorMatrix` fix (`L4-3`), WCAG AA `.ctrl-btn.bw.on` (`5.38:1` L / `6.88:1` D) & `tr.queued-row` (`7.49:1` L / `8.87:1` D, `L4-7`), `drawPile` 2-row narrow header & `genomeChart` `"Per chr"` 14-char truncation (`L4-8`), V4 `T4_NAME`/`bestEvCell`/`bestEvVal` (`L4-10`), `#/methods`/`#/ageing`/`#/reads`/`#/run`/`#/samples` microcopy & V4 gating (`L4-11`, `L4-12`), `geneStrip` mobile clamp (`L4-13`), `onVis(tick)` reuse + `seriesStep` cache key (`L4-14`). Verified: `282 passed, 18 skipped, 0 failed`, `page-units.mjs` pass, `check-pack.mjs` `0` mismatches, `wallabyCheck({ most: 1200 })` `ok: true` (`0` problems), `@adversary-2` `VERDICT: PASS`.
> - **Loop 3 (`L3-1`..`L3-16`):** Fixed `cli.py` HiFi `platform=` omission & `/work/longread_tmp` temp BAM, cached `.ont.mmi`/`.hifi.mmi` + `samtools sort -m 384M`, `run_longread_cohort.ps1` skip-complete `$dlIn` guard + `scan.log` tee (`L3-1`); fixed `donor_span_for` / `_canonicalize_locus` (`L3-2`), `wallabyCheck()` `ok: true` (`0` problems across `1,200` pages, `L3-3`), `gradeChips` clear/all trap (`L3-4`), **`-6.4 KB` safe JS/HTML recovery (`without_data = 711,684 / 720,000 B`, `+8,316 B` free, `L3-5`)**, V4 `verdictWhy`/`#why` rail/`proofGapText`/plain labels/`is_vector` `origin_tag` (`L3-6`, `L3-7`), WCAG AA dark heatmap & light `.has-sc`/`.st-pill b` (`L3-8`), `wallaby_control.py` archive/scan regexes (`L3-9`), `best_join` proven-split preference (`L3-10`), `per_sample` parity (`L3-11`), `390px` mobile & Ageing SVG fixes (`L3-12`), heatmap O(S×D) caching (`L3-13`), `donorTrack` edge clamp (`L3-14`), V4 secondary labels (`L3-15`), `48-run.js`/`app.js` visibility pause + dead `_study_key_for` removal (`L3-16`).
> - **Tier 5 Option 1:** MECE 5-Tier kept (`tier_schema=5`), 4-bucket Tier 5 sub-classification (`Decoy / Vector`, `Compartment / Paralog / Donor-absent`, `Repeat / Artifact`, `Unproven junction`), Tier-5-only `Block reason` chip bar, severity-sorted `HELD_CAUSES`/`flagCodes`.
> - **`pFosill` TruSeq adapter quarantine (`L2-3`):** 5 UniVec `pFosill-2/3/4` contigs tagged `sub_kind: "sequencing_adapter"` in `data/ref_genomes/screen_v5/donors.json` (0 `scan_key` invalidation, 0 biological 25-mer overlap). Both `out/` and `out_enriched/` reranked cleanly: `results.json` **`129.0 MB → 69.7 MB` (-46%)**, transfers **`9,623 → 3,368`** (`6,255` pure-adapter suppressed, `152` mixed biological rescued), loci **`67,208 → 34,008`**, **`neg_ctrl_raw_k = 0`**, all 5 contigs retained in `donor.contigs`/`screen.cells`.
> - **Low-RAM halt root cause fixed (`L2-1` + `L2-2`):** `keep-going.ps1` now polls `\Memory\Available MBytes`, deducts live `Pool Nonpaged Bytes` + sibling-container reserve, tracks/stops `dropcache_loop.sh`, fixes `Downloads=6` & JSON stderr traps; `outputs/overnight/dropcache.sh` widened; `C:\Users\gaming\.wslconfig` caps WSL2 at `26GB` with `autoMemoryReclaim=gradual` on next reboot.
> - **UI/Viz/WCAG/Self-check:** `wallabyCheck({ most: 450 })` = `ok: true` (`0` problems, down from `46`); `.bar-num` collision-free; `390px` mobile `.seg` wrap & matrix spacing clean; WCAG AA ≥ `5.39:1` dark / `6.80:1` light; `PRJNA1129131` deprioritized to `lgt_023_prjna1129131.toml`.

---

## 2. Cohort, Archive, Results & Disk State

Verified `2026-12-30 ~07:47 (UTC+11)`.

### Clean-slate `lgt_ageing` cohort layout & live counts
- **Short-read progress (`outputs/lgt_ageing/out` & `out_enriched`, reranked V4 `tier_schema=6`):** **`62 / 667`** Phase 1 samples done (`3,368` transfers; `34,008` loci; `neg_ctrl_raw_k = 0` across all slices/calibration; `below_cohort_fwer = 0`).
  - **V4 Dispositions:** `Pass: 31` (`P1=16 [15 P1a, 1 P1b #2937]`, `P2=9`, `P3=6`, `P4=0`), `Sub-threshold: 183`, `Ambiguous: 551`, `Compartment: 52`, `Control: 108`, `Artifact: 2,443` (sum = `3,368`; `0` primary FPs in `Pass`).
  - **Legacy `tier` compatibility:** `T1=16, T2=9, T3=6, T4=173, T5=3,164`.
  - **`origin_tag` (sum `3,368`):** `foreign_euk_te=1,679`, `viral_provirus=511`, `viral_episome_risk=504`, `dietary_mt=247`, `bacterial_mge=203`, `other=191`, `lab_tool=33`.
- **Queued Phase 1 batches:** `19` remaining files (`lgt_004..022`, with `PRJNA1129131` deprioritized to `lgt_023_prjna1129131.toml`) in `datasets/queue_lgt/`.
- **Phase 2 reserve queue:** `646` runs across `22` files in `datasets/queue_lgt_phase2/`.
- **Phase 1 long-read cohort:** `115` runs (`SRR24181842`/`SRR24181843` HBV positive controls FIRST, then `76` HiFi + `37` ONT) in `datasets/addons/lgt_longread_phase1.toml`.
- **Master ordered plan:** `datasets/lgt_ageing_plan.json` (`667` rows `#1..#667`, `SRR592257` at `#43`).

### Reference & donor libraries (`screen_v5` + `sentinel_v2` + `wallaby_nt_v2`)
- **Human recipient:** `data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz` (cross-checked against `hs1.fa.gz`), `data/annotation/gencode.v50.genes_exons.gtf.gz`, `data/annotation/hg38.rmsk.te.bed.gz`, `data/annotation/hg38.cpgIslandExt.bed`.
- **Primary Illumina library (`screen_v5`):** `data/ref_genomes/screen_v5/donors.fa` — **`28,487` sequences, `105.77 Mb`** (`1,326` virus, `5,614` bacterial_mge, `19,229` foreign_euk_te [19,218 Dfam 4.0 curated non-mammalian families], `23` euk_microbe_diet, `2,295` negative_control; `9,839` mammalian firewall families). Cached `k=25` binary gate index (`241,846,566` k-mers; `2.15 GB` sieve + `4.29 GB` table; RTX 5080 `GpuGate` verified `gpu_init=7.59s`, `vram_limit_gb=7.94`).
- **Offline add-on screens (`watch_archive.ps1`):** `sentinel-scan` (`data/ref_genomes/sentinel_v2/sentinel_index.json` — **`18` buckets / `769` markers**, `5,792,400 bp`, `90,943` N-masked), `denovo-scan`, `MMseqs2 easy-search` (`data/mmseqs2_db/wallaby_nt_v2` — **`81,108` records, `762.41 Mb`** incl. all 19,640 human-masked RefSeq Viral genomes, `V5|`, uncapped `DFAM_EUK|`, `sentinel_v2`, and `HUMAN_SELF|*` firewall), then `wallaby rerank --cohort-plan` → `outputs/lgt_ageing/out_enriched/`.

### Disk, memory & Docker volumes
- **`C:\`:** `667.0 GB` free / `1,861.9 GB`
- **`D:\`:** `3,711.0 GB` free / `3,726.0 GB`
- **Host RAM / Non-paged pool:** `15.7–16.3 GB` non-paged pool pre-reboot — reboot clears it and activates `C:\Users\gaming\.wslconfig` (`memory=26GB`, `autoMemoryReclaim=gradual`)

---

## 3. Architecture, Codebase Map & Recent Milestones

### Repository layout
- `wallaby/` — Python engine (`cli.py`, `pipeline.py`, `stream.py`, `fetch.py`, `gate.py`, `gpu_gate.py`, `evidence.py`, `loci.py`, `rank.py`, `results.py`, `ageing.py`, `transposon.py`, `clonality.py`, `sentinel.py`, `denovo.py`, `report.py`).
- `wallaby/site/` — Single-page results UI compiled and minified by `wallaby/report.py` (`index.html`, `style.css`, `js/*.js`).
- `tools/` — Daemons & helpers (`keep-going.ps1`, `watch_archive.ps1`, `bandwidth-schedule.ps1`, `run_longread_cohort.ps1`, `wallaby_control.py`, `build_mmseqs_db.py`, `write_addons_status.py`, `prune_archive.py`, `backfill_failed.py`, `host-sampler.ps1`, `disk-watchdog.ps1`, `shrink-docker-disk.ps1`, `backup-docker.ps1`, `page-units.mjs`, `make-index.ps1`, dataset/library builders).
- `tests/` — Engine and website test suites (`test_report.py`, `test_results.py`, `test_denovo.py`, `test_sentinel.py`, etc.).
- `datasets/` — Active study manifests & metadata (`lgt_ageing.toml`, `lgt_ageing_plan.json`, `queue_lgt/`, `queue_lgt_phase2/`, `addons/lgt_longread_phase1.toml`, `sample_metadata.json`; legacy 5k manifests archived under `archive_5000_legacy/`).
- `data/` — Reference genomes, active donor libraries (`screen_v5/`, `sentinel_v2/`), GENCODE/RepeatMasker/CpG annotations, and `mmseqs2_db/wallaby_nt_v2` (older `screen_v2/`, `screen_v3/`, `screen_v4_addon/`, `sentinel/` are retained as historical inputs).
- `docs/` — Technical docs (`assessment.md`, `gpu.md`, `human-reference.md`, `transposons.md`, `results-format.md`, `website-redo.md`) and `docs/handover/` (`08-website.md`, `memory/`, untracked `history/`).
- `workflows/`, `docker/*`, `dash/`, `notebooks/` — Original 2021 WDL/Cromwell pipeline kept for reference.
- `outputs/` (git-ignored) — Live results (`lgt_ageing/out/`, `lgt_ageing/out_enriched/`, `lgt_ageing/addons/`, `lgt_longread/`), `queue/`, `.host/`, `rescue_2026-12-23/` (verified snapshot + `verify.ps1`), `docker-backup/`.

### Recent commits on `rewrite-2026-12` (unpushed)
- `dacfb26` — Fix Reads below-graph QA polish (`null` append, `Also matches` grouping, SVG halo/legend, `mechBadge`, unified Against count; baseline `without_data = 713,977 / 720,000 B`).
- `ca080b4` — Consolidate and deduplicate Reads page below-graph sections.
- `96b25f7` — Improve Reads legend with overhang swatches and view-accurate keys.
- `d4a4e61` — Remove global insertion ranking; sort silently by tier, fragments, and cautions.
- `c5fc5bc` — Clarify mechanistic fingerprint and add bidirectional cross-organism insertion links.
- `4124813` — Update `HANDOVER.md` for Wave 2 MECE 5-Tier, Ageing v2, and localhost controls.
- `2d53d06` — Visual-first Ageing Tab v2 UI (`41-ageing.js`, `drawOverviewAge()`, `#m-ageing`: 4-node Roadmap SVG, dual Q-A/Q-B hero, 5-stage clickable funnel, study swimlane, log sufficiency ruler, GENCODE v50/gnomAD v4.1 selection card, Bulk Clonal-Sweep lane, Q-A/Q-B scorecards; combined `without_data(empty) = 713,889 / 720,000 B`).
- `b8ed5fb` — MECE 5-Tier UI across website (`Tier 1 · Complete` through `Tier 5 · Blocked`, `⊘` icon, `--t5` WCAG AA, `MAIN` `[1,2]->[3]->[4]` fallback never auto-opening T5, `numt_paralog` caution wiring, and client-side `AUTO_TIER5` legacy 4-tier upgrade with exact `rank.py` parity).
- `1fd896d` — Aligned `readsStatusTag` with overview-tables `tsdEndTag` labels.
- `414098c` — MECE 5-tier backend (`rank.py`, `TIER_SCHEMA = 5`), NUMT paralog gate (`numt_paralog`), and transposon fingerprinting upgrades (`transposon.py`).
- `354453d` — Ageing statistical engine v2 (`wallaby/ageing.py`, `schema_version = 2`: A1 donor-permuted Poisson score, A3 dual Age-70 & Age 60+ ceilings, B1/B2 GENCODE v50 + gnomAD v4.1 baseline, Bulk lane, 5-stage funnel) + longread L+R flanks/TSD/span factor fixes.
- `cc802ea` — Fixed Reads verdict/TE contradictions, overhauled TSD/termini viz, linked `shared_junction` samples, consolidated weak toggle.
- `39c2d55` — Added localhost run & bandwidth control server (`tools/wallaby_control.py` on `127.0.0.1:8771`, wired into `app.js` / `48-run.js` + `bandwidth-schedule.ps1`) and fixed `#/run` 24h cross-restart telemetry gaps (`run.history`).
- `0607024`..`26b343e` — Overview/tables UX (`TSD & ends` multi-select filter defaulting to `All`, donor/control pills, inverted Genes × Donors, Evidence Map fix, plain-English job stage names).
- `b6018db`..`a9dd9ea` — Wave 2+ OOM/aria2c resilience, short donor labels, donor deduplication + offset remapping (`176` duplicates merged).
- `9e7b209` — Site-wide wording/clutter cleanup (removed `View: Enriched`, `Check` top tab, duplicate `Full breakdown`, Overview `Excluded:` footer, `Jump to` strip, Donors library fold, Methods dev crumbs; plain-English `Stray hits` / `Background` / `Saved archives`; capped no-JS prelude donors at top 10).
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
.\tools\keep-going.ps1 -Status -QueueDir datasets\queue_lgt -ArchiveMount D:\wallaby_archive
.\tools\watch_archive.ps1 -Status -OutRoot outputs\lgt_ageing -LongreadRoot outputs\lgt_longread
.\tools\bandwidth-schedule.ps1 -Status
.\tools\run_longread_cohort.ps1 -Status -OutRoot outputs\lgt_longread
docker ps --format "table {{.ID}}\t{{.Names}}\t{{.Image}}\t{{.Status}}\t{{.Ports}}"

# Stop commands (only when owner asks or at a safe batch/idle boundary)
.\tools\keep-going.ps1 -Stop
.\tools\watch_archive.ps1 -Stop
.\tools\bandwidth-schedule.ps1 -Stop
.\tools\run_longread_cohort.ps1 -Stop

# Exact restart commands (run as persistent/IsDaemon background tasks or in a dedicated shell;
# NEVER spawn via Start-Process inside a short-lived run_command — Windows Job Object kills children on exit)
powershell -NoProfile -ExecutionPolicy Bypass -File tools\keep-going.ps1 -Run -Dataset lgt_ageing -QueueDir datasets\queue_lgt -Threads 32 -DiskGB 1000 -Downloads 6 -InFlight 12 -ArchiveMount D:\wallaby_archive -ArchiveDir /archive -StopWhenEmpty
powershell -NoProfile -ExecutionPolicy Bypass -File tools\watch_archive.ps1 -Watch -OutRoot outputs\lgt_ageing -LongreadRoot outputs\lgt_longread -Threads 4
powershell -NoProfile -ExecutionPolicy Bypass -File tools\bandwidth-schedule.ps1 -Run -DayMbps 50 -Downloads 6 -StartHour 7 -EndHour 22 -PollSeconds 30
powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_longread_cohort.ps1 -NightOnly -Manifest datasets\addons\lgt_longread_phase1.toml -OutRoot outputs\lgt_longread -Threads 10 -DayStartHour 7 -DayEndHour 22
```

### Static site server & live page rebuilds
```powershell
# Localhost run/bandwidth control server (run as persistent/IsDaemon task, NOT Start-Process inside a short command)
python3.14 tools\wallaby_control.py

# Static site server & live page rebuilds
# Recreate wallaby-static on 127.0.0.1:8770 if stopped
docker run -d --name wallaby-static --restart unless-stopped -p 127.0.0.1:8770:8770 -v C:/Users/gaming/programming/wallaby/outputs:/o:ro dformoso/wallaby-engine:2026.12 -m http.server 8770 --directory /o --bind 0.0.0.0

# Refresh addons_status.json on demand
python3.14 tools\write_addons_status.py

# Atomic rebuild of out/index.html and out_enriched/index.html (never touch results.json; use PID-suffixed temp HTML)
@'
import json, os, pathlib
from wallaby.report import write_page
for sub in ("outputs/lgt_ageing/out", "outputs/lgt_ageing/out_enriched"):
    d = pathlib.Path(sub)
    data = json.loads((d / "results.json").read_text(encoding="utf-8"))
    tmp = d / f".hot.{os.getpid()}.index.html.tmp"
    write_page(data, tmp)
    os.replace(tmp, d / "index.html")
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
1. **Clean-slate `lgt_ageing` progress (`keep-going.ps1` / `watch_archive.ps1`):** Legacy `transposon_hgt_300` / `handoff_batch2.ps1` handoff is complete/superseded (manifests archived under `datasets/archive_5000_legacy/`). Monitor `lgt_ageing` Wave 3+ progress and `outputs\queue\wallaby-control.pid` for the live `wallaby_control.py` PID (`10:21` snapshot listed it as `pending launch`).
2. **Long-read night resume & `wallaby_scratch` space:** Verify `SRR24181842` (`112.1 GB`) resumes at `22:00` and deletes its raw `.sra` after `longread-scan` writes `roi.bam` + `longread.json`. Watch `wallaby_scratch` and `C:\` free space.
3. **Review `lgt_ageing` `out_enriched` MECE 5-Tier calls:** Review active `Tier 1 · Complete` / `Tier 2 · Strong` calls as waves finish (the earlier `73` `Probable` call note referred to the cleared legacy `transposon_hgt_300` 4-tier run).
4. **External `D:\` archive capacity:** Monitor `D:\wallaby_archive` growth (~`1.6–2.0 GB`/genome vs `3,716.0 GB` free in the `10:21` snapshot) and plan selective Profile B retention (`tools/prune_archive.py`) well before filling the 4 TB drive.

### Decisions waiting for owner approval
- **Git push / merge:** Whether to merge `rewrite-2026-12` into `master` and/or push to PUBLIC `origin` (`dformoso/wallaby`) — audit commits first.
- **`.wslconfig` memory:** Raising WSL2 Docker VM cap (e.g., to ~`52 GB` + `wsl --shutdown`/reboot) would allow more parallel alignment overlap.
- **Full Dfam/RefSeq expansion:** Growing the library past ~`17M` k-mers (where the RTX 5080 GPU gate wins 2–4× over CPU threads).
- **Deferred / completed cleanup notes:** Wave 2 (`1a06eb6` UI dedup/copy/T5 parity, `c0835aa` Python cleanup, `94fbdbb` ops/docs sync) and Bucket C cleanups are landed (`zech_helene_bg` Poisson bound label, `kitome_demoted = 5`, unified canonical `NUMT_GENE_RE`, stale `v.rank` tie-breaks replaced, `tests/test_ranking.py` + 3 exclusive fixtures and 6 dead scripts deleted, 8 historical builders archived under `tools/archive/` with `tools/archive/README.md`, `tests/test_repeats.py` synced to MECE 5-Tier). Stopped `review-streaming-run` review remains unrun.
