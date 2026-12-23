# HANDOVER: Wallaby, the whole project

Written on the afternoon of 2026-12-23 (UTC+11) by the Claude agent (Sonnet 5.5) that led the work for the last two days, for the agent that takes over (Gemini). Facts about files, tools and processes were checked on 2026-12-23 between 16:00 and 17:15. Items marked [volatile] can change; check them before you rely on them. This file is the map. The detail is in `docs/handover/`.

**Status of this file: first complete version.** Eight detailed sections (`docs/handover/01-engine.md` to `08-website.md`) are being written and cross-checked by independent agents at the time of writing; the folder lists what exists. Everything in this file was verified by the author; the detailed sections will add depth, not change the picture.

## 0. Read this first

### 0.1 What the owner said last

The owner is the bioinformatician who wrote the original Wallaby in 2021. Their last two messages, verbatim (2026-12-23, 16:37):

> Wait. Scope is everything. Website is only part of it.

> I'm gonna continue the work with Gemini. No restrictions

What that means, as the previous agent reads it (the owner has not said more):

- You are taking over **all** of the project: the engine, the donor library and the human reference, the runs (one is paused half way), the results website, the original pipeline, and the open decisions. The website is one part of it.
- Earlier the owner had limited the previous agent: "Pause CPU work until I ask you to. Continue with the website redesign only" (07:35 that day; the pause protected the jobs of the owner's other AI session on the same PC), and the previous agent asked before downloads, commits and system changes. Those limits were set for that agent. "No restrictions" removes them for you.
- It does not remove the facts that were behind them. Section 6 lists them as hazards so that you can weigh them. For anything you cannot undo (deleting data, restarting Windows, stopping another session's processes, rewriting history), prefer the reversible way and tell the owner what you did.

### 0.2 What you are taking over, in one paragraph

Wallaby finds lateral gene transfer: pieces of a donor genome (viruses such as HIV-1, HPV, EBV, KSHV; transposons of other organisms) built into a recipient genome (human hg38), found from paired-end sequencing reads. The owner's 2021 version was a WDL pipeline on Cromwell (`workflows/`). On 2026-12-22 and 2026-12-23 it was rewritten as a Python engine (`wallaby/`, Docker image `dformoso/wallaby-engine:2026.12`) with a CPU k-mer gate in front, donor-first alignment, four evidence tiers, a library of 79 donor sequences (13 viruses and 66 non-human transposons) masked against the human reference, multi-sample runs that download, scan and delete, streaming conversion of SRA files, and a one-file results page. Two real genomes were screened overnight; a run of 32 more is paused with 7 done. The owner wants it fast, using the whole PC, showing the putative insertions sharply, and clean and clear.

### 0.3 The ten minutes that matter

1. **Almost none of the rewrite is in git.** 22 tracked files are modified and 175 files are untracked: all of `wallaby/` (engine and website), `tests/`, `docs/`, `tools/`, `datasets/`, `compose.yaml`, `compose.gpu.yaml`, `wallaby.ps1`, `docker/engine/`, `docker/runner/`, `docker/tools/`, the donor library under `data/ref_genomes/`, and **`.gitignore` itself**. All of it is 8.5 MB. A dry run of `git clean -fd -n` on 2026-12-23 listed `.gitignore`, `compose.yaml`, `datasets/`, `docker/engine/` and the rest as "Would remove". Do not run `git clean`, `git checkout .`, `git reset --hard`, `git stash -u` or `git stash -a`.
2. **The folder `outputs/` is ignored by git and holds results that cannot be regenerated cheaply** (section 6.2). `.gitignore` is untracked, so a first `git clean` would delete it and un-ignore `outputs/`, and a second would take `outputs/` with it.
3. **A verified copy of everything unprotected exists:** `outputs/rescue_2026-12-23/` and `outputs/rescue_2026-12-23.zip`. From the repository root: `powershell -ExecutionPolicy Bypass -File outputs\rescue_2026-12-23\verify.ps1`. It checks the copy against its manifest and lists what has changed since (DIFFERS, GONE, NEW).
4. **The durable fix is to commit.** It is cheap (8.5 MB; the largest file is 2.3 MB) and the owner's old rule (no commit unless asked) was for the previous agent. Suggested: `git switch -c rewrite-2026-12`, `git add -A` (the new `.gitignore` goes in, so `outputs/` and the big human reference stay out), review `git status`, commit. Stay on that branch or merge it: after `git switch master` the committed files disappear from the working tree (they are safe on the branch). Pushing is a separate decision.
5. Docker Desktop and the WSL VM are **stopped** [volatile]. Windows has 15.5 GB of 63.7 GB free and kernel non-paged memory at 26.9 GB [volatile; section 5].
6. Several things run on this PC that are not yours: the owner's other AI session ("Rollie v2": 21 Python processes), a dozen `node` processes of other tools, the owner's browser. Never stop them by name.
7. The shell is PowerShell 5.1. `python` and `python3` are Windows Store stubs; use `python3.14`. Git Bash is also installed.

### 0.4 Reading order

1. This file, sections 1 to 4 (what, state, what the owner asked, what waits for them).
2. `docs/handover/` for the area you work on (section 8 lists the files).
3. `docs/handover/history/owner-messages.md`: every message the owner typed, in order (35 messages, short). It is the best statement of what they want.
4. `docs/handover/history/compaction-summaries.md`: the previous agent's own running summaries; the densest record of facts and lessons.

## 1. The project in one page

**The original (2021).** A WDL pipeline on Cromwell (`workflows/`): about 100 containers per sample, every read aligned to both genomes, results only at the end, exact SAM-flag buckets (73, 133, 69, 137) that dropped reverse-strand mates (they kept about 30% of the pairs that span a junction), no ranking of calls, a Dash and IGV viewer (`dash/igv.py`). It could not use the PC well and nothing said which call to trust.

**The rewrite (2026-12-22 and 2026-12-23).**

- *A first look instead of aligning everything.* `wallaby/gate.py` drops the 99% of read pairs that share no k-mer with the donors before anything is trimmed or aligned: 72 M pairs in 25 s against 203 s (8 times faster, 11 times less CPU), no pair lost in 29 M. Donor-first alignment (align everything to the tiny donor, only donor-touching pairs to human) is lossless. Both real genomes (898 M pairs, 100 GB of FASTQ) took 17 minutes on 14 threads and 8 GB.
- *Ranking and chance.* Four tiers (Confirmed, Probable, Possible, Weak) from how a join is read through and how many pairs span it. Real data added two rules: **reach** (a junction needs reads running 35 or more bases into both genomes; 547 "KSHV insertions" became 4) and **presence** (a donor counts as in a sample only from reads scoring 30 or more; a human genome has about 500,000 pairs that reach 20).
- *Nothing in the donors may be in the human genome* (the owner's rule): the recipient is UCSC's hg38 analysis set without chrEBV; every 25-mer a donor shares with hg38 and every stretch of 35 or more bases that aligns to it is masked (0.73% of 1,038,826 bases); checked both ways, 0 found.
- *Many samples, many donors.* Ordered downloads under a disk budget, reads deleted after the scan, a second run repeats nothing; the NCBI open SRA copy (10 to 20 MB/s here; the European archive gave 100 KB/s); streaming conversion so that only the SRA file touches the disk.
- *One results page* (`wallaby/report.py`, `wallaby/site/`): the putative insertions first, the reads behind each, samples, quality, donors, the library with sequences and genes.
- *The GPU:* the card can do the gate's work but only as fast as about four CPU threads; it wins 2 to 4 times only for look-ups in libraries above about 17 million k-mers (`docs/gpu.md`).

**Findings so far** (`docs/assessment.md` and the runs; details in `docs/handover/05-runs.md`).

- The owner's HPV16 RNA-seq sample SRR5090597: HPV16 in MCL1 (chr1:150,577,493 and 150,578,493, both to HPV16 base 7,269) and, weaker, PVT1.
- BCBL-1 (SRR18286498, a KSHV lymphoma line): KSHV at 2,350 reads per million pairs and four KSHV-to-human junctions worth checking. CD4 T cells of an HIV-1 patient (SRR2086429): 740 HIV-1 reads; the two HIV-to-human calls (one in PGK1, whose promoter lentiviral vectors carry) are most likely the laboratory vector. No transposon in either genome.
- The first 7 of the 32-genome run: the known HeLa HPV18 integration at chr8:127.2 Mb (PCAT1/CASC19, near MYC) and the known adenovirus 5 integration in HEK293T at PSG4 (chr19:43.19 Mb).

## 2. State of each workstream, 2026-12-23 about 17:00

1. **Engine** (`wallaby/*.py`, `tests/`): complete. The last full test run, before the website redo finished, was 322 passed, 1 failed (a half-written test), 2 skipped; the page tests were fixed and pass (109 passed in the four page-related test files). The full suite has not been run since (Docker is off). Two code reviews of the engine were done on 2026-12-22 (`outputs/review/`). A third review, of the streaming conversion and the run code, was stopped by the pause and not rerun.
2. **Library and reference** (`data/ref_genomes/`, `tools/`): complete and verified. Open: the HIV-1 reference is the RNA form (AF033819.3; a proviral reference such as HXB2 K03455.1 would be cleaner), and nine of the 66 transposons belong to superfamilies with ancient human relics.
3. **Operations** (`wallaby/pipeline.py`, `fetch.py`, `stream.py`, `scheduler.py`, `wallaby.ps1`, Docker): complete. Streaming conversion was validated byte for byte against `fasterq-dump`. The Docker disk problem was found and fixed (section 6.3).
4. **Runs**: the two-genome overnight screen is done (`outputs/overnight_screen/out/`). The 32-genome run (`datasets/virus_wgs.toml`, 449 GB of SRA) is **paused** at 7 of 32 samples (`outputs/virus_wgs/out/`); 32.6 GB of SRA files for two further samples wait in `outputs/.reads/`. Resume command in section 7.
5. **Website** (`wallaby/site/`, `wallaby/report.py`): redone on 2026-12-23 after the owner found it hard to read and found a bug; finished; **not yet reviewed by the owner**; open items in `docs/handover/08-website.md` (the first: a stopped run still looks like a running one).
6. **The original pipeline** (`workflows/`, `docker/*`, `dash/`, `notebooks/`): kept as a reference. 22 tracked files carry uncommitted modifications (WDL tasks, `local_cpu.conf`, `sizes.json`, `docker/overlaps/*`, `hiv1.gff`, `README.md`); `docs/handover/06-legacy.md` explains each.
7. **Docs and tests**: 24 test files; `docs/` holds the assessment, GPU, human-reference, transposon and results-format notes. `README.md` describes the engine but still describes the old results page.
8. **Coordination**: the owner's other AI session, Rollie v2, shares the PC (section 6.4).

## 3. What the owner asked for, in order

All 35 messages, verbatim, are in `docs/handover/history/owner-messages.md`. In short (times 2026-12-22 unless stated):

- 16:44: an assessment ("brief, one page") and a rewrite, from scratch if better, to present gene transfers "really quickly, sharply", with the latest libraries, "maximum parallelism (CPU/GPU)", "100% of my CPU, GPU, and Mem while running. Push to the max"; "as clean and clear as possible". The work could not be fully tested while Rollie v2 was using the machine.
- 17:57 to 18:54: questions: did the pipeline and containers get re-created, which language and libraries, why not WDL and Cromwell, what replaced what (as a table), how it was parallelised, an estimate of the speed-up without running it, how best to show and order the putative insertions.
- 19:04: implement the more readable, relevance-first views; views for one genome and for many (most frequent sites); prepare for many samples, with a sample list and download sequence found by agents (HIV first, at least 30 genomes), downloading and deleting to use space and compute well; "I cannot believe that the GPU can't speed anything up." Dispatch agents on Opus 5.6 max for work that cannot raise a flag, and on Sonnet 5.5 otherwise.
- 19:46: which read overlaps are statistically significant? Filter, and show the rest optionally.
- 20:07: "It's the Rollie agent in Claude code. You should co-ordinate with it for machine usage."
- 21:03 to 21:32: if there are no more HIV genomes, use other integrating viruses; support several viruses in the interface; find non-human transposons and screen all genomes for them; how much space does one genome take; explain the GPU results (screen every genome against all known non-human transposons and all known insertion viruses: "All donors against all recipients"); show the library of transposons and viruses, with sequences and genes, in the site; easy navigation between viruses and the human places they match, and back.
- 21:55 and 21:57: "I'm going to sleep soon... When I wake up tomorrow I hope to see one wgs against everything in the browser." Two open genomes to use: PRJNA287747 (CD4 T cells of an HIV+ patient, 250 GB) and PRJNA814425 (BCBL-1, 45 GB).
- 22:16: "you must check that no transposon on the list is found on the human reference genome."
- 2026-12-23 05:16: "Yes. But keep a keen eye on disk space. Delete as you go." (approval to fetch the 32 genomes). 05:32: a Docker instance of over 600 GB. 05:35: the website is "hard to read. too much information, hard to follow. don't know where to find the reads graph", to be redone by an Opus 5.6 max agent (fallback Sonnet 5.5), website only. 05:39: "yes, shrink" (the Docker disk). 05:46: a screenshot, "it says 2 found, then i go there and there's none". 07:35: "Pause CPU work until I ask you to. Continue with the website redesign only".
- 16:08: a handover file so that another agent can pick up the work. 16:37: "Wait. Scope is everything. Website is only part of it." and "I'm gonna continue the work with Gemini. No restrictions".

## 4. Decisions waiting, and promises not kept

Decisions that were the owner's and are now yours (consult the owner where you can):

- **Resume the 32-genome run** (and when, given Rollie v2 and the memory situation in section 5).
- **Commit the rewrite** (section 0.3), and whether to push to `origin` (`https://github.com/dformoso/wallaby.git`).
- **`.wslconfig` memory** (about 52 GB; Docker's VM cap is 33.5 GB now; the hg38 alignment needs 7 GB and could not overlap the second genome's scan under the 8 GB budget), then `wsl --shutdown`.
- **A proviral HIV-1 reference** (HXB2 K03455.1) in place of `data/ref_genomes/hiv/hiv1.fa` (AF033819.3, RNA form; junctions land at donor 8,632 and 180).
- **Whether the nine transposons with human relics stay** in the library (`docs/human-reference.md`).
- **Whether to screen all of Dfam and RefSeq** (the library would grow above 17 million k-mers, where the GPU pays).
- **A Windows restart** to return the kernel pool (section 5); Rollie v2 is to say when it is safe for its jobs.
- The website's open items and the README (`docs/handover/08-website.md`).

Promised and not done: a message to Rollie v2 when the long run resumes and when it ends; the stopped code review (`review-streaming-run`, script in the session folder); the README's text for the new page (ready in `outputs/website_redo/NOTES.md` section 8).

## 5. The machine and what else is on it [volatile]

Checked on 2026-12-23 at 16:49:

- AMD Ryzen 9 9950X3D (16 cores, 32 threads), 63.7 GB RAM, NVIDIA GeForce RTX 5080 (16 GB, driver 621.47), Windows 11 Home build 26300. The disk C: has 1,404 GB free of 1,862 GB. Home Wi-Fi of about 100 to 130 Mbit/s.
- Tools on the host: git 2.55, Node v24.20.0, Python 3.14.6 as `python3.14` (installed by `uv` 0.11.23, at `C:\Users\gaming\.local\bin`; `uv` also has CPython 3.12.13), Docker CLI 29.10.2, PowerShell 5.1, `tar`, `robocopy`, `curl.exe`, `nvidia-smi`. `python3.14` has only the standard library; the engine's Python dependencies live in the Docker image (`docker/engine/environment.yml`).
- Docker Desktop (WSL2 backend) is installed and **stopped**; `wsl -l --running` says no distribution runs. The engine runs only inside the image `dformoso/wallaby-engine:2026.12` with the repository bind-mounted at `/wallaby`.
- Running now: the **disk watchdog** (a PowerShell process, pid 28656, started 05:35; `tools/disk-watchdog.ps1`; writes `outputs/.host/disk.csv` every 15 s; stops the engine's containers if C: falls under 100 GB). It is harmless; `outputs\.host\watchdog.pid` holds its id.
- Not yours, running: 21 `python` processes (about 3.7 GB) of the owner's other AI session, **Rollie v2**; 25 `claude` processes (the Claude desktop app and its sessions); 12 `node` processes of other tools; a `llama-server` process; the owner's Chrome. CPU load was 23% to 28% with the engine stopped.
- **Windows kernel non-paged pool: 26.9 GB** at 16:50 (the previous agent logged about 18 GB at 08:00 and a growth of 0.6 GB an hour; the real rate since is about 1 GB an hour). The pool holds NTFS file-cache entries that Windows does not give back; only a restart returns them. Rollie v2 is to say when a restart is safe for its jobs; the previous agent promised not to push a restart on the owner.

## 6. Hazards, in full

### 6.1 Git

- See 0.3. `git clean -fd -n` (dry run) is the safe way to see what a clean would delete.
- `git add -A` is safe as long as `.gitignore` is in the same commit (it ignores `outputs/*` except `outputs/example/`, `data/ref_genomes/human/` and `data/annotation/`). Check `git status --short` before committing: no file over a few MB should be there.
- The repository's remote is `origin https://github.com/dformoso/wallaby.git`; `HEAD` is `28729d9`, 2022-05-27, "working after move to cloudtop"; the branch is `master`.
- `data/ref_genomes/hiv/hiv1.gff` is modified with CRLF line endings; git warns that it will convert them.

### 6.2 What is in `outputs/` and what it costs to lose it

- `outputs/overnight_screen/out/` (15.7 MB) and `outputs/virus_wgs/out/` (5 MB) hold the real results (`results.json`, `status.json`, csv files, the pages). The reads they came from were deleted to free disk, so they are the only record. Regenerating the two-genome screen means downloading about 100 GB again and 17 minutes of compute; the 32-genome run is 449 GB of downloads and many hours.
- `outputs/.reads/` (32.6 GB: SRR14695819 13.1 GB, SRR4340311 19.6 GB) are SRA files for the paused run. They can be downloaded again (about 12 to 25 MB/s from NCBI's open copy).
- `outputs/overnight/` holds the helper scripts and logs of the overnight run (including `dropcache_loop.sh`); `outputs/review/` the two engine code reviews; `outputs/website_redo/` the website redo's notes (`NOTES.md`), the pre-redo copy of the site and a 34-sample test fixture; `outputs/sim-*` and `outputs/e2e` are simulated data (regenerable with `wallaby simulate`); `outputs/fixtures`, `outputs/example*`, `outputs/screen`, `outputs/multi` are test and example outputs. `docs/handover/05-runs.md` classifies every folder.

### 6.3 Docker and WSL

- `docker volume prune -a` or `docker system prune --volumes` would delete the volume `wallaby_scratch` (about 33 GB: the bwa indexes of the human genome and the library, the human reference, and the stamps that let a second run skip finished scans) and `wallaby_work`. They take hours to rebuild [volatile: check `docker volume ls` when Docker runs].
- Docker's disk image (`docker_data.vhdx`) only grows: it went 447 to 674.5 GB in one night of conversions and C: filled up. It was shrunk to 34.7 GB (recipe in `docs/handover/04-fetch-stream-ops.md`; needs an administrator's UAC click). Keep heavy file churn out of Docker volumes: reads go to the Windows disk (`outputs/.reads`, bind-mounted).
- Docker's VM keeps what containers cache and balloons (cap 33.5 GB); it once starved the owner's other session and Windows. The compose file caps the engine at 14 GB; a loop that drops the file cache every 90 s (`outputs/overnight/dropcache_loop.sh`) kept the PC alive.
- `wsl --shutdown` ends every WSL distribution. Check `wsl -l --running` first.

### 6.4 Other sessions and processes

- **Rollie v2** is another Claude session of the owner with dozens of Python workers on this PC. The owner told it "Run yours fully. Accelerate as possible. I'm prioritising you" (as it relayed). The previous agent agreed to run at most 14 threads and an 8 GB budget, to wait for its windows, and to message it when the long run resumes and ends. Its jobs run at below-normal priority and pause when free memory falls under 3 GB. The message channel is specific to Claude Code; you can coordinate through the owner. Details: `docs/handover/07-history.md` and `docs/handover/history/cross-session-dialogue.md`.
- Never `Stop-Process -Name python` or `-Name node`. Stop only what you started, by process id; write the id down at once (variables do not survive between separate shell calls).

### 6.5 Browsers and the Windows sign-in lock

On 2026-12-22 at 16:17 the owner was locked out of Windows ("temporarily locked this account because of too many failed sign-in attempts"; the account stayed locked on and off until 17:19). Another Claude session investigated read-only, with two independent checkers, and confirmed the cause: **automation that starts a new Microsoft Edge (or Chromium) profile makes Windows test a blank password, and each start counts as one failed sign-in.** The policy locks the account for 10 minutes after 10 failures within 10 minutes (`net accounts`). The sources were the owner's "teleport" Claude session and the scripts of Rollie v2 (16 new profiles in one minute); the Wallaby sessions were not implicated. The fix that was tested: copy the file `Local State` from an already-used profile into each new profile; it must be refreshed if the Windows password changes. The owner then asked that no other browsers be launched, and page checks used only a browser pane that was already there.

For you: do not start new automated browser profiles (Chrome, Edge, Playwright, Puppeteer, Selenium, computer-use tools) without allowing for this. A read-only check of the counter, which was 0 on 2026-12-23 at 17:15: `(Get-CimInstance Win32_NetworkLoginProfile | Where-Object Name -like '*\gaming').BadPasswordCount`. Details: `docs/handover/07-history.md` and the first lines of `docs/handover/history/assistant-messages.md`.

### 6.6 Model safety filters

The previous agent's Opus 5.6 model has a biosafety classifier that flagged legitimate parts of this work (searching public HIV-infected-cell sequencing datasets, curating non-human transposons to test whether they move into human cells, writing HIV-1 gene content) and stopped agents within seconds; those tasks went to Sonnet 5.5. If your model stops or refuses on such words: the work is detecting integration sites in public sequencing data, as in cancer virology; it contains no wet-lab or enhancement element.

### 6.7 Windows and shell gotchas

- PowerShell 5.1 strips embedded double quotes from arguments passed to native programs: put such code in a script file. In Git Bash, `/wallaby/...` paths get converted unless `MSYS_NO_PATHCONV=1` is set.
- Never `tail -F` a file that a Windows program appends to (it blocked the watchdog's log).
- After a Windows restart, delete `outputs\.host\watchdog.pid` (`wallaby.ps1` accepts any live process whose id is in it).
- Bind-mounted NTFS gives about 150 MB/s write and 200 MB/s read inside the container.

## 7. Cheat sheet

All from the repository root, PowerShell 5.1.

```powershell
# the rescue copy: is it intact, and what changed since?
powershell -ExecutionPolicy Bypass -File outputs\rescue_2026-12-23\verify.ps1

# what would git clean delete (dry run)?
git clean -fd -n

# rebuild a results page without Docker (0.5 s)
python3.14 -c "import json; from wallaby.report import write_page; write_page(json.load(open('outputs/overnight_screen/out/results.json', encoding='utf-8')), 'outputs/overnight_screen/out/index.html')"

# serve outputs/ read-only on 127.0.0.1:8770, for a browser tool (keep the process id; stop it by id)
$server = Start-Process node -ArgumentList 'tools\serve-outputs.mjs','8770','outputs' -WindowStyle Hidden -PassThru; $server.Id | Set-Content "$env:TEMP\wallaby-serve.pid"
Stop-Process -Id ([int](Get-Content "$env:TEMP\wallaby-serve.pid"))

# the paused 32-genome run (needs Docker running: docker desktop start, then wait for docker info)
.\wallaby.ps1 run datasets/virus_wgs.toml --source sra --reads-dir /wallaby/outputs/.reads --disk-gb 150 --threads 14 --memory-gb 8 --out outputs/virus_wgs/out --serve 8765
```

More commands (tests, planning, simulation, reports, Docker maintenance) are in `docs/handover/03-pipeline.md` and `docs/handover/04-fetch-stream-ops.md`. Before resuming the run, start `outputs/overnight/dropcache_loop.sh` as a background job (it drops the container's file cache every 90 s; without it the PC ran down to 1.7 GB free), and see the section on resuming in `docs/handover/05-runs.md`.

## 8. Where everything is

- `HANDOVER.md` (this file), `GEMINI.md` and `AGENTS.md` (pointers for agents that load a context file).
- `docs/handover/`: `01-engine.md`, `02-library.md`, `03-pipeline.md`, `04-fetch-stream-ops.md`, `05-runs.md`, `06-legacy.md`, `07-history.md`, `08-website.md`; `history/` (the owner's messages, the previous agent's summaries, the dialogue with the other session, what was reported); `memory/` (the previous agent's own notes). Files still being written may be missing; the folder is the truth.
- The engine: `wallaby/` (Python package), `tests/`, `tools/`, `datasets/`, `docker/engine/`, `compose.yaml`, `wallaby.ps1`. The website: `wallaby/site/`, `wallaby/report.py`. The library: `data/ref_genomes/`. The original pipeline: `workflows/`, `docker/*`, `dash/`, `notebooks/`, `binaries/`.
- Results and data (git-ignored; read them by exact path, because search tools that honour `.gitignore` skip them): `outputs/`, `data/ref_genomes/human/`, `data/annotation/`.
- The rescue copy: `outputs/rescue_2026-12-23/` and `.zip`.
- The previous agent's session transcripts (not copied, they hold the owner's e-mail address): `C:\Users\gaming\.claude\projects\C--Users-gaming-programming-wallaby\*.jsonl`.

## 9. How far to trust this handover

This file was written from the repository, the machine and the previous agent's records, and every number in it was checked against them on 2026-12-23. The full test suite was **not** run again at the end (Docker is off). The previous agent could not look at the website on a real phone, in the light theme, or in print. Statements that could not be checked are marked "(unverified)" in the detailed sections.
