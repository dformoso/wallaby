# Instructions for AI agents working in this repository (Gemini and others)

You are taking over the whole Wallaby project from another AI agent (Claude). Read `HANDOVER.md` in this folder first. It covers everything: the Python engine, the donor library and the human reference, the multi-sample runs (a long one is running), the results website, the original WDL pipeline, the history of what the owner asked for, and the decisions that wait for the owner.

Before you touch anything:

1. The rewrite is committed on the branch `rewrite-2026-12`. Stay on it (or merge it): `git switch master` removes the rewrite from the working tree. `outputs/` is git-ignored and holds the real results, 32 GB of SRA files and the Docker backup: never run `git clean -fdx`. A verified copy of the code and the small results is in `outputs/rescue_2026-12-23/` (check it with its `verify.ps1`).
2. A 32-genome run is running in Docker (resumed 2026-12-24 after a pause for Rollie v2): `.\tools\resume-virus-wgs.ps1 -Status` shows it on one screen. Do not stop other people's processes: the owner's other AI session ("Rollie v2") shares this PC.
3. The owner's latest words, and what they change for you, are in `HANDOVER.md` section 0. The owner's own messages, in order, are in `docs/handover/history/owner-messages.md`.

Use PowerShell 5.1 syntax for shell commands (this is Windows 11) and `python3.14`, not `python`.