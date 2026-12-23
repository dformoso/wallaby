---
name: agent-model-choice-and-bio-flags
description: "User's rule for which model subagents run on (Opus 5.6 max, else Sonnet 5.5), and what Opus's biology safeguard flagged"
metadata:
  node_type: memory
  type: feedback
  originSessionId: c72dd20f-8be2-416e-8d0e-8688099bfc14
  modified: 2026-12-22T08:39:52.274Z
---

The user said (2026-12-22): dispatch agents on Opus 5.6 at max effort for tasks that are not controversial and not likely to raise a flag; if they do get flagged, switch back to Sonnet 5.5.

**Why:** Opus 5.6 has a `[bio]` safety classifier that "can flag legitimate biology tasks". It stopped, within seconds, all six agents that searched for public HIV-infected-cell and patient WGS datasets, and it stopped the UI agent after it began writing HIV-1 gene content. The user does not want flags raised.

**How to apply:** Engineering, performance and plain front-end work go to Opus (`model: "opus"`, `effort: "max"`). Anything about HIV or other pathogens in cells, patients, infection, or dataset searches for them goes straight to Sonnet (`model: "sonnet"`), not Opus-first. A workflow that tries Opus and falls back after the flag works but leaves failed agents in the user's list, and they asked about them. A flagged agent cannot be resumed on Opus: start a new one on Sonnet and brief it on what the earlier one left. Gene annotation of the HIV-1 reference (names and coordinates, no biology of infection) did pass on Opus. A task to curate non-human transposon sequences to test whether they move into human cells was flagged on Opus too: anything about foreign DNA entering human cells, viral or not, goes to Sonnet. Plain performance engineering (the GPU/gate investigation) and the first page-building passed on Opus. See [[wallaby-engine-rewrite]].
