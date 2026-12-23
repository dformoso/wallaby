# Instructions for AI agents working in this repository (Gemini and others)

You are taking over the whole Wallaby project from another AI agent (Claude). Read `HANDOVER.md` in this folder first. It covers everything: the Python engine, the donor library and the human reference, the multi-sample runs (one is paused half way), the results website, the original WDL pipeline, the history of what the owner asked for, and the decisions that wait for the owner.

Two things before you touch anything:

1. **Almost none of the rewrite is in git.** The folder `wallaby/` (the whole engine and the website), `tests/`, `docs/`, `tools/`, `datasets/`, the compose files and 175 files in all are untracked, and `.gitignore` itself is untracked. `git clean`, `git checkout .`, `git reset --hard` and `git stash -u` would destroy work that exists nowhere else. A verified copy is in `outputs/rescue_2026-12-23/` (check it with its `verify.ps1`). Read the section "Hazards" of `HANDOVER.md`.
2. The owner's latest words are in `HANDOVER.md` section 0. The detail for each area is in `docs/handover/`, and the owner's own messages, in order, are in `docs/handover/history/owner-messages.md`.

The machine is a Windows 11 PC shared with another AI session of the owner ("Rollie v2"); use PowerShell 5.1 syntax for shell commands.
