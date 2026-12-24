# HANDOVER: Wallaby, the whole project

Written on the afternoon of 2026-12-23 (UTC+11) by the Claude agent (Sonnet 5.5) that led the work for the last two days, for the agent that takes over (Gemini). Facts about files, tools and processes were checked on 2026-12-23 between 16:00 and 17:15. Items marked [volatile] can change; check them before you rely on them. This file is the map. The detail is in `docs/handover/`. Last updated 2026-12-24 at about 17:27 (the owner's Claude weekly quota stood at 93% used, so expect little more Claude work); for the live state of the run use `.\tools\resume-virus-wgs.ps1 -Status`.

**Status of this file:** complete, and every number in it was checked on 2026-12-23. Detailed per-area sections (`01-engine.md` to `07-history.md`) were planned but **not written**: the agent survey that was to write them was stopped to save the owner's token budget. What exists instead: `docs/handover/08-website.md` (the website, finished and verified), `docs/handover/memory/` (the previous agent's notes), `docs/handover/history/` (the owner's messages in order, the previous agent's own summaries, the dialogue with the other session; kept out of git on purpose), `docs/` (assessment, GPU, human reference, transposons, results format) and the code with its tests. For the engine, read the code: `wallaby/` is about 1 MB and its docstrings say what each part is for.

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

Wallaby finds lateral gene transfer: pieces of a donor genome (viruses such as HIV-1, HPV, EBV, KSHV; transposons of other organisms) built into a recipient genome (human hg38), found from paired-end sequencing reads. The owner's 2021 version was a WDL pipeline on Cromwell (`workflows/`). On 2026-12-22 and 2026-12-23 it was rewritten as a Python engine (`wallaby/`, Docker image `dformoso/wallaby-engine:2026.12`) with a CPU k-mer gate in front, donor-first alignment, four evidence tiers, a library of 79 donor sequences (13 viruses and 66 non-human transposons) masked against the human reference, multi-sample runs that download, scan and delete, streaming conversion of SRA files, and a one-file results page. Two real genomes were screened overnight; a run of 32 more has ended on 2026-12-24 at 19:55 (second pass): 31 done, 1 failed, 32 in all. The owner wants it fast, using the whole PC, showing the putative insertions sharply, and clean and clear.

### 0.3 The ten minutes that matter

1. **The rewrite is committed, on a branch.** On 2026-12-23 it was committed as `20ff268` on the branch `rewrite-2026-12` (203 files), with a second commit for the website completion and the new tools. `master` does not have it. **Stay on `rewrite-2026-12`** (or merge it into `master`): after `git switch master` the engine disappears from the working tree (it stays safe on the branch). Nothing is pushed; `origin` is `https://github.com/dformoso/wallaby.git`.
2. **Left untracked on purpose:** `docs/handover/history/` (the owner's informal messages, a sign-in incident, and a security note about another of the owner's projects). Do not commit or push it without reading it. It is in the rescue copy.
3. **`outputs/` is git-ignored and holds what cannot be rebuilt cheaply** (section 6.2): the real results, 32 GB of SRA files for the run, the Docker backup. `git clean -fdx` would delete all of it. Do not run it.
4. **Verified copies:** `outputs/rescue_2026-12-23/` and `.zip` (code, small results, history, checksums; `verify.ps1` lists what changed since) and `outputs/docker-backup/` (the engine image, 0.7 GB, and the 14.4 GB volume `wallaby_scratch`; restore steps in the header of `tools/backup-docker.ps1`).
5. **The keep-going runner is running** (started 2026-12-24 at 21:48). `.\tools\keep-going.ps1 -Status` shows it on one screen; `-Stop` stops it (finished samples are kept; a start resumes). It keeps ONE dataset, `datasets/virus_wgs.toml` (the name stays because the saved scans are filed under it), so that every genome is on ONE results page, `outputs\virus_wgs\out\index.html`: it appends the next batch of `datasets\queue` to the dataset (`tools\append_runs.py`) and runs it again, reusing every scan already made. The dataset held 42 runs at 21:57 on 2026-12-24 (the 31 finished ones reused; the 2 overnight genomes, which had to be downloaded again, and 9 HIV-1 runs are new to it); the queue still holds 70 verified samples (about 2 TB). When the queue is empty it asks `tools\find_wgs.py` (an ENA search, no model) for more, and there is no limit. If the page says "Stopped? Last news N min ago" while the engine container is up, look for `could not update status.json` in the engine's `docker logs`: on 2026-12-24 at 22:10 a hung `tools\host-sampler.ps1` held `outputs\.host\host.csv`, so the heartbeat could not read it and wrote no status for 20 minutes (a second sampler left over from a run stopped by hand had made it worse). Stopping the sampler of the run by its PID cured it (the Windows Restart Manager names the holder of a locked file). Fixed from the next round on: `wallaby/cli.py` writes the status even when the file cannot be read, and the sampler keeps one shared file handle. This run's sampler was restarted by hand and ends by itself after 12 hours. It halts itself only when the kernel non-paged pool passes 30 GB, free memory stays under 3 GB for 15 minutes or C: has under 150 GB free: it then writes `outputs\queue\HALTED.txt` (restart Windows, delete that file, start again). The ONE site is `http://127.0.0.1:8770/` (it sends the reader to that page, which follows the run over http; the Docker container `wallaby-static` now restarts by itself). ERR3242037 is commented out of the dataset (the decoder crashes on it every time) until the skip-range option exists. Known limit: one page for hundreds of samples needs the data diet first (see the ranking bullet in section 4): `results.json` was 85.5 MB at 32 samples, so the page gets heavy from about 100 samples and breaks near 200. Before that, **the 32-genome run has ended on 2026-12-24 at 19:55 (second pass): 31 done, 1 failed, 32 in all** (summary in `outputs\virus_wgs\FINISHED.txt`; results in `outputs/virus_wgs/out/`). `.\tools\resume-virus-wgs.ps1 -Status` shows progress on one screen; `-Stop` stops it (finished samples are kept; a later start resumes). Docker Desktop is up for it. Rollie v2 was told. The live page is `http://127.0.0.1:8765/` while the run lives (at 21:45 it showed 19 putative insertions in 9 samples and followed the run with no console errors); the finished pages are served by the Docker container `wallaby-static`, for example `http://127.0.0.1:8770/overnight_screen/out/index.html` (both for this PC only).
6. Windows was restarted at 17:24 on 2026-12-23: kernel non-paged memory fell from 26.9 GB to 3.1 GB and about 29 GB of RAM was free at 21:25. The old watchdog process died with the restart; `wallaby.ps1` starts a new one.
7. Several things on this PC are not yours: the owner's other AI session ("Rollie v2", with many Python workers), a dozen `node` processes of other tools, the owner's browser. Never stop them by name.
8. The shell is PowerShell 5.1. `python` and `python3` are Windows Store stubs; use `python3.14`. Git Bash is also installed.

### 0.4 Reading order

1. This file, sections 1 to 4 (what, state, what the owner asked, what waits for them).
2. `docs/handover/history/owner-messages.md`: every message the owner typed, in order (35 messages, short). It is the best statement of what they want.
3. `docs/handover/memory/wallaby-engine-rewrite.md`: the previous agent's own notes: decisions, measured facts, lessons that are not obvious from the code.
4. `docs/handover/08-website.md` if you work on the page; `docs/assessment.md`, `docs/gpu.md`, `docs/human-reference.md`, `docs/transposons.md`, `docs/results-format.md` and `README.md` for the engine; then the code.
5. `docs/handover/history/compaction-summaries.md`: the previous agent's running summaries (long; search it, do not read it end to end).

## 1. The project in one page

**The original (2021).** A WDL pipeline on Cromwell (`workflows/`): about 100 containers per sample, every read aligned to both genomes, results only at the end, exact SAM-flag buckets (73, 133, 69, 137) that dropped reverse-strand mates (they kept about 30% of the pairs that span a junction), no ranking of calls, a Dash and IGV viewer (`dash/igv.py`). It could not use the PC well and nothing said which call to trust.

**The rewrite (2026-12-22 and 2026-12-23).**

- *A first look instead of aligning everything.* `wallaby/gate.py` drops the 99% of read pairs that share no k-mer with the donors before anything is trimmed or aligned: 72 M pairs in 25 s against 203 s (8 times faster, 11 times less CPU), no pair lost in 29 M. Donor-first alignment (align everything to the tiny donor, only donor-touching pairs to human) is lossless. Both real genomes (898 M pairs, 100 GB of FASTQ) took 17 minutes on 14 threads and 8 GB.
- *Ranking and chance.* Four tiers (Confirmed, Probable, Possible, Weak) from how a join is read through and how many pairs span it. Real data added two rules: **reach** (a junction needs reads running 35 or more bases into both genomes; 547 "KSHV insertions" became 4) and **presence** (a donor counts as in a sample only from reads scoring 30 or more; a human genome has about 500,000 pairs that reach 20).
- *Nothing in the donors may be in the human genome* (the owner's rule): the recipient is UCSC's hg38 analysis set without chrEBV; every 25-mer a donor shares with hg38 and every stretch of 35 or more bases that aligns to it is masked (0.73% of 1,038,826 bases); checked both ways, 0 found.
- *Many samples, many donors.* Ordered downloads under a disk budget, reads deleted after the scan, a second run repeats nothing; the NCBI open SRA copy (10 to 20 MB/s here; the European archive gave 100 KB/s); streaming conversion so that only the SRA file touches the disk.
- *One results page* (`wallaby/report.py`, `wallaby/site/`): the putative insertions first, the reads behind each, samples, quality, donors, the library with sequences and genes.
- *The GPU:* the card can do the gate's work but only as fast as about four CPU threads; it wins 2 to 4 times only for look-ups in libraries above about 17 million k-mers (`docs/gpu.md`).

**Findings so far** (`docs/assessment.md` and the runs).

- The owner's HPV16 RNA-seq sample SRR5090597: HPV16 in MCL1 (chr1:150,577,493 and 150,578,493, both to HPV16 base 7,269) and, weaker, PVT1.
- BCBL-1 (SRR18286498, a KSHV lymphoma line): KSHV at 2,350 reads per million pairs and four KSHV-to-human junctions worth checking. CD4 T cells of an HIV-1 patient (SRR2086429): 740 HIV-1 reads; the two HIV-to-human calls (one in PGK1, whose promoter lentiviral vectors carry) are most likely the laboratory vector. No transposon in either genome.
- The first 7 of the 32-genome run: the known HeLa HPV18 integration at chr8:127.2 Mb (PCAT1/CASC19, near MYC) and the known adenovirus 5 integration in HEK293T at PSG4 (chr19:43.19 Mb).

## 2. State of each workstream, 2026-12-23 about 21:30

1. **Engine** (`wallaby/*.py`, `tests/`): complete. Tests run in Docker on 2026-12-23: 283 passed, 1 skipped in 5 minutes (everything except the two page-test files) and 86 passed, 1 skipped in 14 s for the page tests. Two code reviews of the engine were done on 2026-12-22 (`outputs/review/`); a third, of the streaming conversion and the run code, was stopped by the pause and never rerun.
2. **Library and reference** (`data/ref_genomes/`, `tools/`): complete and verified. Open: the HIV-1 reference is the RNA form (AF033819.3; a proviral reference such as HXB2 K03455.1 would be cleaner), and nine of the 66 transposons belong to superfamilies with ancient human relics.
3. **Operations** (`wallaby/pipeline.py`, `fetch.py`, `stream.py`, `scheduler.py`, `wallaby.ps1`, Docker): complete. Streaming conversion was validated byte for byte against `fasterq-dump`. The Docker disk problem was found and fixed (section 6.3). The engine image and the volume `wallaby_scratch` are exported to `outputs/docker-backup/`.
4. **Runs:** the two-genome overnight screen is done (`outputs/overnight_screen/out/`). The 32-genome run (`datasets/virus_wgs.toml`, 449 GB of SRA) was paused at 7 of 32, **resumed at 21:25 on 2026-12-23, paused at 22:02 for Rollie v2 (9 done) and resumed again on 2026-12-24**; it **has ended on 2026-12-24 at 19:55 (second pass): 31 done, 1 failed, 32 in all**. Results and the live page are written to `outputs/virus_wgs/out/`. **Result:** 30 of 32 samples done in 6.0 hours of engine time (Windows saw the CPU 83% busy on average, memory peak 53.6 GB); 142 putative insertions in 27 samples (41 confirmed, 101 probable; donors ebv 55, kshv 24, htlv1 21, HIV-1 15, hpv18 5, hadv5 5, sv40 4, Tn3 4, hbv 4, hhv6b 2, one each of IAP, Ty3 and B2) and 16,549 weaker places. **Not finished:** sample ERR3242037 failed twice (fastq-dump 3.4.1 segfaulted on spots 340,671,343 to 341,034,839 both times, also after a fresh download: see the retry note below); SRR32055197, which was stuck at the evidence stage, finished on the retry. **Look first at:** the non-human transposon hits (Tn3, IAP, Ty3 and B2 are bacterial, mouse and yeast elements: probably contamination of those samples, not transposition; unverified) and the top-ranked confirmed call, chrM to HHV-6 (12 fragments with a split read: mitochondrial DNA against a viral reference is a classic artifact; unverified). **Retry outcome (2026-12-24 19:55):** SRR32055197 finished, so 31 of 32 samples are done. ERR3242037 failed again at the same spot range after a fresh download, so the cause is the decoder (fastq-dump 3.4.1) or the data at that range, not the download. Options: an engine option to skip that range (about 363,000 of its 340 million spots, roughly 0.1%, logged as a partial sample); or decode that sample with fasterq-dump (needs about 12 times the SRA size of disk); or ENA's FASTQ (about 100 KB/s here, too slow for a sample this size). The final results and page are in `outputs/virus_wgs/out/`; `outputs\virus_wgs\FINISHED.txt` has the summary. The final page is `outputs/virus_wgs/out/index.html`, also at `http://127.0.0.1:8770/virus_wgs/out/index.html`.
5. **Website** (`wallaby/site/`, `wallaby/report.py`): redone on the morning of 2026-12-23 and completed in the evening by an Opus 5.6 agent: the stopped-run banner, a lighter first screen, polish, light-theme and print checks, README text, a fresh-clone test fixture. The previous agent checked it (the real pages are byte-identical to a rebuild from the sources; the page tests pass; the "Stopped?" banner was seen on the real page). **The owner has not reviewed it.** Never checked: other browsers, a real phone, real paper. The live view during a real run was checked at 21:45 on 2026-12-23: it follows the run, no console errors. Per-base IGV-style reads need engine changes. Details: `docs/handover/08-website.md`.
6. **The original pipeline** (`workflows/`, `docker/*`, `dash/`, `notebooks/`): kept as a reference. 22 of its tracked files carried uncommitted edits (WDL tasks, `local_cpu.conf`, `sizes.json`, `docker/overlaps/*`, `hiv1.gff`; their origin was not traced); they are committed with the rest.
7. **Docs and tests:** 24 test files; `docs/` holds the assessment, GPU, human-reference, transposon and results-format notes and `docs/website-redo.md`; `README.md` was brought up to date for the page.
8. **Coordination:** the owner's other AI session, Rollie v2, shares the PC (section 6.4).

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

- **Push `rewrite-2026-12` to `origin`**, and whether to merge it into `master`. Check first that the repository is private and what is in the commits (the history digests are not).
- **`.wslconfig` memory** (about 52 GB; Docker's VM cap is 33.5 GB now; the hg38 alignment needs 7 GB and could not overlap the second genome's scan under the 8 GB budget), then `wsl --shutdown`.
- **A proviral HIV-1 reference** (HXB2 K03455.1) in place of `data/ref_genomes/hiv/hiv1.fa` (AF033819.3, RNA form; junctions land at donor 8,632 and 180).
- **Whether the nine transposons with human relics stay** in the library (`docs/human-reference.md`).
- **Whether to screen all of Dfam and RefSeq** (the library would grow above 17 million k-mers, where the GPU pays).
- **More confidence per call (the previous agent's advice, 2026-12-23).** IGV-style per-base reads (R1 and R2, bases, mismatches) are worth adding only in a small form. They mostly catch artifacts that the tiers do not model (low-quality or mismatch-heavy tails, support from one strand, repeat overhangs, chimeric library artifacts) and give the exact junction sequence for PCR or long-read validation. They do not change true calls, and judging a junction by eye can mislead. Build, in this order: (1) computed quality metrics in the engine for every call (junction base quality, mismatch density near the breakpoint, overhang complexity, strand balance, duplicate collapse), able to feed the tiers; (2) a junction panel for confirmed and probable calls only: the consensus junction sequence with per-base support, a few fields per supporting read (R1/R2, strand, mapping quality) and about 150 human bases around the join (a few MB; the functions to change are in `docs/website-redo.md` section 5); (3) re-scan only the samples with confirmed or probable calls (a small download). Do not stop the running job for this. Cheaper confidence first: compare the called sites with the published sites of each cell line in `datasets/virus_wgs.toml` once the run ends (recall on real data); add common lab vectors and contaminants to the donor library (the HIV-1/PGK1 call is probably vector structure, which per-base reads would not resolve); count a breakpoint seen in independent samples as stronger.
- **Better ranking of the putative insertions (the owner's idea of 2026-12-24, with the previous agent's assessment).** Today's tiers already use how many independent fragments resolve the join to the base (split reads), whether a spanning pair agrees, and whether both ends of the insertion were found (`wallaby/rank.py`, `tier_of`; the rules are in `meta.tiers` of `results.json`). On the 32-genome run: tier 1 is 61% both-ends, 100% split reads, 93% with a spanning pair; tier 2 is 78% pair-only; tiers 3 and 4 are about 95% one-sided split reads with a median reach of 21 to 22 bases (a real junction needs 35). The owner's points hold: both junctions beat one; base-exact split reads plus pairs beat either alone; diversity of start positions, overhang lengths and strands (independent molecules, not duplicates or one clone) is not scored yet. Missing signals: the donor breakpoint at the expected viral end (LTR ends for HIV-1 and HTLV-1), a short, consistent target-site duplication (long microhomology is worse, not better) and consistent orientation on both sides, strand balance, clonality (supporting fragments over local coverage), the sample's chimera background (grows with viral abundance times human coverage), and artifact classes: chrM, lab vectors (the PGK1 call), other-species contamination (mouse IAP and B2, bacterial Tn3, yeast Ty3), germline ciHHV-6 at telomeres, repeats and low mappability, recurrence across unrelated samples. Review of this idea by a second agent (2026-12-24, which read the real results): do NOT sort by evidence type first (456 calls with both ends but a flank reaching under 35 bases, all in tiers 3 and 4, would outrank the published HeLa HPV18 sites); split reads are not inherently better than pairs (pairs resist short-overhang artifacts, so split-only must not outrank pair-only unless reach is 35 or more on both sides); add the split fraction (four KSHV tier-1 calls have thousands of fragments but 5 to 17 split reads), the chance score `log10_e` (depth matters: some samples are under 1x), and the rule that a call without stored reads (reads exist for only 144 of 16,691 calls) never outranks one with reads; `tier_of` counts fragments ending at the base, and the order inside a tier is by number of samples first (rank.py:220), which favours recurrence. Revised plan, one agent, website only: (1) a checklist computed in `prepare()` of `10-model.js`, each row showing its ticks with numbers: each join has 2 or more split fragments and reach of 35 or more; split fraction 10% or more; 2 or more pairs; microhomology 10 or less; host-side gap or overlap 25 or less; significant by `log10_e`; not chrM, not an other-species donor, not low uniqueness; an LTR-end bonus for HIV-1 only; failures become caution chips (`v.flags`, so counts, filters and the self-check keep working; violet, blue and orange stay unused for them); (2) the default order is checks passed, then engine tier, then fragments, chosen by an address field; the engine tier stays a sort option; (3) a "How this rank is made" panel on each insertion, a fingerprint column and CSV export; (4) a collapsed overview strip of 120 px or less on the Insertions page (not a new Overview page); (5) acceptance on a slim fixture of the top 200 transfers: the known sites (HeLa chr8:127.2 Mb, HEK293 adenovirus chr19, HIV-1 chr1) in the top 15 and the chrM and KSHV pile-ups out of the top 10, with a before and after table of the top 20 for the owner. Later and separate: the engine (study and note per sample, strand and start diversity, LTR rows, keep reads by the new score, one grade in `tier_of`), the data diet in `report.py` (`results.json` is 85.5 MB and the page 13.9 MB at 32 samples, about 2.7 MB a sample, so `JSON.parse` breaks near 200 samples; the weight is prose, gene models and by-sample data of the weak calls), then a "Where" page (genes, chromosomes, hotspots in tabs) and the group matrix. Open question for the owner: which chart is "the heatmap of human genes vs donors" (the code has only a samples by sites matrix)?
- **Finding of 2026-12-24: some "Probable" calls are repeat artifacts.** Example: transfer #1715 (chr2:32,916,223-32,916,632 with KSHV), tier 2 only through the rule "5 or more spanning pairs": its best join has 0 split reads (the transfer has 27 at other bases), no donor coordinate, 559 fragments end at one human base but no read runs on into the virus; every donor-side match is the same 20-base stretch of KSHV (positions 25,766 to 25,785, often repeated inside one read: a tandem motif, under the 35 bases a real junction needs); 6,899 stored rows are 2,664 distinct human placements (336 identical at one place); the call is seen at the same place in 13 of 42 unrelated samples; its chance score (log10_e about -94,900) is meaningless because it assumes random placement, which a repeat is not. `tier_of` (wallaby/rank.py:69) makes a call Probable on 5 or more spanning pairs whatever the donor side looks like, and `short_overhang` (rank.py:57) demotes a join only if 2 or more split reads resolve it, one side reaches under 35 bases and fewer than 3 pairs span it, so 3 pairs waive the check. Second example, a Confirmed call: #6770 (chr7:155,571,025 with KSHV:25,785, 6 samples): 13 split fragments, reach 123 and 24 (no read goes more than 24 bases into KSHV; 35 is the minimum), tier 1 only through the pairs waiver (16 pairs). The order inside a tier favours calls seen in more samples. Of 101 tier-2 calls, 79 are pair-only and unresolved and 5 of those recur in 3 or more samples. Engine fixes (a separate job, not the website's): (1) a pair-only call may reach tier 2 only if its donor-side mates cover at least 35 distinct donor bases in at least 3 distinct placements; (2) identical pairs count once; (3) an unresolved call at the same coordinates in 5 or more unrelated samples gets an artifact flag, not a bonus; (4) a chance model that knows repeats. Until then the page's checklist (the ranking item above) is what separates them.
- **The owner's review of the website** (section 2, item 5).

Promised and not done: the stopped code review of the streaming and run code (`review-streaming-run`; its script is in the previous agent's session folder).

## 5. The machine and what else is on it [volatile]

Checked on 2026-12-23 between 16:49 and 21:30:

- AMD Ryzen 9 9950X3D (16 cores, 32 threads), 63.7 GB RAM, NVIDIA GeForce RTX 5080 (16 GB, driver 621.47), Windows 11 Home build 26300. C: had 1,390 GB free of 1,862 GB at 21:25. Home Wi-Fi of about 100 to 130 Mbit/s.
- Tools on the host: git 2.55, Node v24.20.0, Python 3.14.6 as `python3.14` (installed by `uv` 0.11.23, at `C:\Users\gaming\.local\bin`; `uv` also has CPython 3.12.13), Docker CLI 29.10.2, PowerShell 5.1, `tar`, `robocopy`, `curl.exe`, `nvidia-smi`. `python3.14` has only the standard library; the engine's Python dependencies live in the Docker image (`docker/engine/environment.yml`). The repository has no git user name or e-mail set: the commits were made as "Claude <noreply@anthropic.com>".
- Docker Desktop (WSL2 backend, VM memory cap 33.5 GB) is **up**, started at about 21:10 for the tests, the backup and the run. Images: `dformoso/wallaby-engine:2026.12` (2.8 GB), `-overlaps`, `-runner`, `-tools`. Volumes: `wallaby_scratch` (14.4 GB), `wallaby_work`, `wallaby_pkgs`. The engine runs only inside the image, with the repository bind-mounted at `/wallaby`.
- Windows was restarted at 17:24 on 2026-12-23. Kernel non-paged pool was 26.9 GB at 16:50 (growing about 1 GB an hour: NTFS cache entries that only a restart returns) and 3.1 GB at 21:20 on 2026-12-23, then 8.2 GB at 21:48 on 2026-12-24 (about 0.7 GB an hour while runs go on). The runner halts itself at 30 GB; a restart of Windows is the only cure.
- Running now (the keep-going runner), yours to watch: the run (`.\tools\resume-virus-wgs.ps1 -Status`), its cache-dropping loop (Git Bash, `outputs/overnight/dropcache_loop.sh`), and the host sampler and disk watchdog that `wallaby.ps1` starts (the watchdog writes `outputs/.host/disk.csv` every 15 s and stops the engine's containers if C: falls under 100 GB).
- Not yours: **Rollie v2**, the owner's other AI session (its big runs finished on 2026-12-24; a small helper of at most 8 Python programs goes on until about 02:30 and its page stays up on port 8000: leave both running); the Claude desktop app and its sessions; a dozen `node` processes of other tools; a `llama-server` process; the owner's Chrome.

## 6. Hazards, in full

### 6.1 Git

- The rewrite is committed on `rewrite-2026-12` (see 0.3). `git status` should show only `docs/handover/history/` as untracked. Stay on the branch, or merge it: `git switch master` removes the rewrite from the working tree (it stays on the branch).
- `.gitignore` is tracked now. It ignores `outputs/*` (except `outputs/example/`), `data/ref_genomes/human/` and `data/annotation/`; check `git status --short` before any `git add -A`: nothing over a few MB should be new.
- `git clean -fdx` deletes ignored files too, which means `outputs/`. Never run it. A plain `git clean -fd` now only removes `docs/handover/history/`. `git clean -n` is the safe dry run.
- The repository's remote is `origin https://github.com/dformoso/wallaby.git`; `master` is at `28729d9` (2022-05-27, "working after move to cloudtop"). Nothing was pushed.
- `data/ref_genomes/hiv/hiv1.gff` has CRLF line endings; git warns that it will convert them.

### 6.2 What is in `outputs/` and what it costs to lose it

- `outputs/overnight_screen/out/` (15.7 MB) and `outputs/virus_wgs/out/` (5 MB) hold the real results (`results.json`, `status.json`, csv files, the pages). The reads they came from were deleted to free disk, so they are the only record. Regenerating the two-genome screen means downloading about 100 GB again and 17 minutes of compute; the 32-genome run is 449 GB of downloads and many hours.
- `outputs/.reads/` (32.6 GB: SRR14695819 13.1 GB, SRR4340311 19.6 GB) are SRA files for the long run (it deletes each after its scan). They can be downloaded again (about 12 to 25 MB/s from NCBI's open copy).
- `outputs/overnight/` holds the helper scripts and logs of the overnight run (including `dropcache_loop.sh`); `outputs/review/` the two engine code reviews; `outputs/website_redo/` the website redo's notes (`NOTES.md`), the pre-redo copy of the site and a 34-sample test fixture; `outputs/sim-*` and `outputs/e2e` are simulated data (regenerable with `wallaby simulate`); `outputs/fixtures`, `outputs/example*`, `outputs/screen`, `outputs/multi` are test and example outputs. `outputs/rescue_2026-12-23/inventory/outputs-inventory.txt` lists every folder with its size.

### 6.3 Docker and WSL

- `docker volume prune -a` or `docker system prune --volumes` would delete the volume `wallaby_scratch` (14.4 GB: the bwa indexes of the human genome and the library, the human reference, and the stamps that let a second run skip finished scans) and `wallaby_work`. They take hours to rebuild; a copy is in `outputs/docker-backup/`.
- Docker's disk image (`docker_data.vhdx`) only grows: it went 447 to 674.5 GB in one night of conversions and C: filled up. It was shrunk to 34.7 GB (recipe in `docs/handover/memory/wallaby-engine-rewrite.md` and `tools/shrink-docker-disk.ps1`; needs an administrator's UAC click). Keep heavy file churn out of Docker volumes: reads go to the Windows disk (`outputs/.reads`, bind-mounted).
- Docker's VM keeps what containers cache and balloons (cap 33.5 GB); it once starved the owner's other session and Windows. The compose file caps the engine at 14 GB; a loop that drops the file cache every 90 s (`outputs/overnight/dropcache_loop.sh`) kept the PC alive.
- `wsl --shutdown` ends every WSL distribution. Check `wsl -l --running` first.

### 6.4 Other sessions and processes

- **Rollie v2** is another Claude session of the owner with dozens of Python workers on this PC. The owner told it "Run yours fully. Accelerate as possible. I'm prioritising you" (as it relayed). The previous agent agreed to run at most 14 threads and an 8 GB budget, to wait for its windows, and to message it when the long run resumes and ends. Its jobs run at below-normal priority and pause when free memory falls under 3 GB. The message channel is specific to Claude Code; you can coordinate through the owner. Details: `docs/handover/history/cross-session-dialogue.md`.
- Never `Stop-Process -Name python` or `-Name node`. Stop only what you started, by process id; write the id down at once (variables do not survive between separate shell calls).

### 6.5 Browsers and the Windows sign-in lock

On 2026-12-22 at 16:17 the owner was locked out of Windows ("temporarily locked this account because of too many failed sign-in attempts"; the account stayed locked on and off until 17:19). Another Claude session investigated read-only, with two independent checkers, and confirmed the cause: **automation that starts a new Microsoft Edge (or Chromium) profile makes Windows test a blank password, and each start counts as one failed sign-in.** The policy locks the account for 10 minutes after 10 failures within 10 minutes (`net accounts`). The sources were the owner's "teleport" Claude session and the scripts of Rollie v2 (16 new profiles in one minute); the Wallaby sessions were not implicated. The fix that was tested: copy the file `Local State` from an already-used profile into each new profile; it must be refreshed if the Windows password changes. The owner then asked that no other browsers be launched, and page checks used only a browser pane that was already there.

For you: do not start new automated browser profiles (Chrome, Edge, Playwright, Puppeteer, Selenium, computer-use tools) without allowing for this. A read-only check of the counter, which was 0 on 2026-12-23 at 17:15: `(Get-CimInstance Win32_NetworkLoginProfile | Where-Object Name -like '*\gaming').BadPasswordCount`. Details: the first lines of `docs/handover/history/assistant-messages.md`.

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
# the keep-going runner (the queue of genome batches, no limit): status on one screen, stop, start
.\tools\keep-going.ps1 -Status
.\tools\keep-going.ps1 -Stop
.\tools\keep-going.ps1

# the older wrapper for one dataset (the 32-genome run): status, stop, start or resume
.\tools\resume-virus-wgs.ps1 -Status
.\tools\resume-virus-wgs.ps1 -Stop
.\tools\resume-virus-wgs.ps1

# the rescue copy: is it intact, and what changed since?
powershell -ExecutionPolicy Bypass -File outputs\rescue_2026-12-23\verify.ps1

# rebuild a results page without Docker (0.5 s); the live run does this itself after each sample
python3.14 -c "import json; from wallaby.report import write_page; write_page(json.load(open('outputs/overnight_screen/out/results.json', encoding='utf-8')), 'outputs/overnight_screen/out/index.html')"

# serve outputs/ read-only on 127.0.0.1:8770, for a browser tool (keep the process id; stop it by id)
$server = Start-Process node -ArgumentList 'tools\serve-outputs.mjs','8770','outputs' -WindowStyle Hidden -PassThru; $server.Id | Set-Content "$env:TEMP\wallaby-serve.pid"
Stop-Process -Id ([int](Get-Content "$env:TEMP\wallaby-serve.pid"))

# tests in Docker: the whole suite (about 6 minutes) and the page tests only (14 s)
docker run --rm --memory 6g -v C:/Users/gaming/programming/wallaby:/wallaby -w /wallaby --entrypoint python dformoso/wallaby-engine:2026.12 -m pytest tests -q -p no:cacheprovider
docker run --rm --memory 4g -v C:/Users/gaming/programming/wallaby:/wallaby -w /wallaby --entrypoint python dformoso/wallaby-engine:2026.12 -m pytest tests/test_report.py tests/test_results.py -q -p no:cacheprovider

# back up the Docker image and the volume again (to outputs\docker-backup)
.\tools\backup-docker.ps1
```

The run's log is `outputs\virus_wgs\run-<time>.log`; its process ids are in `outputs\virus_wgs\run.pids.txt`; the live page is `http://127.0.0.1:8765/`. More about the engine's commands: `wallaby/cli.py`, or `python -m wallaby --help` inside the image.

## 8. Where everything is

- `HANDOVER.md` (this file), `GEMINI.md` and `AGENTS.md` (pointers for agents that load a context file).
- `docs/handover/`: `08-website.md` (the website), `memory/` (the previous agent's own notes), `history/` (the owner's messages, the previous agent's summaries, the dialogue with the other session; untracked on purpose). `docs/website-redo.md` is the website redo's own notes.
- The engine: `wallaby/` (Python package), `tests/`, `tools/` (including `keep-going.ps1`, `append_runs.py`, `make_queue.py`, `find_wgs.py`, `make-index.ps1`, `resume-virus-wgs.ps1`, `backup-docker.ps1`, `serve-outputs.mjs`, `disk-watchdog.ps1`, `host-sampler.ps1`, `shrink-docker-disk.ps1` and the library builders), `datasets/`, `docker/engine/`, `compose.yaml`, `wallaby.ps1`. The website: `wallaby/site/`, `wallaby/report.py`. The library: `data/ref_genomes/`. The original pipeline: `workflows/`, `docker/*`, `dash/`, `notebooks/`, `binaries/`.
- Results and data (git-ignored; read them by exact path, because search tools that honour `.gitignore` skip them): `outputs/`, `data/ref_genomes/human/`, `data/annotation/`.
- Copies: `outputs/rescue_2026-12-23/` and `.zip`; `outputs/docker-backup/`.
- The previous agent's session transcripts (not copied, they hold the owner's e-mail address): `C:\Users\gaming\.claude\projects\C--Users-gaming-programming-wallaby\*.jsonl`.

## 9. How far to trust this handover

This file was written from the repository, the machine and the previous agent's records, and every number in it was checked on 2026-12-23. The tests were run at the end (section 2). Not checked: the website on other browsers, a real phone or paper (its live view during a real run was checked at 21:45); the whole suite was not run after the website's last change (only the page tests were; the rest does not touch the site). Detailed per-area write-ups of the engine, library and operations do not exist: the code and the notes in `docs/handover/memory/` are the sources.
