# Instructions for AI agents working in this repository

Read `HANDOVER.md` first. It is the live operational map for the Wallaby rewrite: active daemons, Docker containers, ports, cohort/archive state, standing instructions, test commands, and hazards.

**Keep `HANDOVER.md` up to date** whenever you start or stop a daemon, change a schedule or limit, rebuild a live service, or receive new standing instructions from the owner.

Before you touch anything:

1. **Git safety:** Stay on branch `rewrite-2026-12` (`git switch master` hides the rewrite). **NEVER `git push`** without explicit owner approval (`origin` is PUBLIC). **NEVER `git clean -fdx`** (`outputs/` is git-ignored and holds live results and backups). Do not commit `outputs/*`, local dataset/queue/metadata files under `datasets/`, large local DBs under `data/`, or `docs/handover/history/`.
2. **Active 5,000-WGS run & shared PC:** Six host PowerShell daemons (`keep-going.ps1`, `handoff_batch2.ps1`, `watch_archive.ps1`, `bandwidth-schedule.ps1`, `run_longread_cohort.ps1`, Docker Desktop keep-alive) and two Docker containers (`wallaby-engine-run*` and `wallaby-static` on `http://127.0.0.1:8770/`) may be running. Do **NOT** stop or restart them unasked, and never kill processes by name (`Rollie v2` shares this PC).
3. **Schedules & storage policy:** Respect the `07:00–22:00` **50 Mbps daytime download cap** (`outputs/.download_limit_kbps`), `22:00–07:00` **night-only long-read download window**, full **5,000 WGS target** (`4,950` Illumina + `50` HiFi/ONT), and **Profile B** `.wra.cram` archiving to `D:\wallaby_archive`.
4. **Environment & tooling:** Windows 11 **PowerShell 5.1** (`;` not `&&`, single-quoted `@' ... '@ | python3.14 -` for inline Python), host `python3.14` (not `python`), Docker image `dformoso/wallaby-engine:2026.12` (`:2026.12-gpu` for runs) with `-e PYTHONPATH=/wallaby`.
5. **UI budget & owner preferences:** Single-file website (`wallaby/report.py`, `wallaby/site/`) with hard cap `PAGE_CODE_LIMIT = 640,000 B`; plain English, concise, no walls of text; details in `HANDOVER.md` §0 and `docs/handover/history/owner-messages.md`.
