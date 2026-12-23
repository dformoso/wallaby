# The results website (wallaby/site and wallaby/report.py)

## What this is and its state

A run of the engine writes `results.json`; `wallaby/report.py` turns it into **one self-contained web page**, `index.html` (no server, no network, no external fonts or scripts). The page holds the whole `results.json` (gzip, then base64) and draws it in the browser. The sources of the page are in `wallaby/site/` (21 files, 371 KB). "The website" means that page and those sources.

On 2026-12-23 the owner found the old page hard to read, could not find the reads graph, and found a bug (the page said "2 found" and the list behind it was empty). One Opus 5.6 agent at maximum effort redid the website that morning (workflow run `wf_a9f306c3-cf0`, 2 h 10 min, 468 tool calls, finished about 07:58). The previous session checked it. State at about 17:00 on 2026-12-23:

- The redesign is finished and built into both real pages: `outputs/overnight_screen/out/index.html` (two real genomes) and `outputs/virus_wgs/out/index.html` (7 of 32 samples; the run is paused).
- The previous session has no word from the owner about whether the new page works for them. Treat it as unreviewed by the owner.
- None of it is in git. The website files are untracked (`wallaby/` is entirely untracked).
- Open items are in the section "Open items" below. The first is a real defect: a stopped run still looks like a running one.

## What the owner wants from it (the test it must pass)

Their words, verbatim, about the page as it was on the morning of 2026-12-23:

> the website it hard to read. too much information, hard to follow. don't know where to find the reads graph or detail similar to what i built originally.

Then, with a screenshot of the old Insertions page (the image is `evidence/owner-bug-screenshot-old-insertions-page.webp` in the rescue pack):

> this looks broken. it says 2 found, then i go there and there's none.

And, from the very first request of the whole project: maximise "display/visualiztion of results. Make sure it's as clean and clear as possible." Also: "Library of transposons and viruses, with the sequences and genes displayed should be shown in the site when possible", and "There should be a way to easily navigate the viruses to the humans that match, and vice versa", and a page for "all the putative insertions for a single wsg, and multiple wsg together (most frequent sites, if any, anything else of interest)".

What the owner built in 2021 (in git: `dash/igv.py`, `notebooks/reading_window.png`): a Dash and IGV tool. The flow is dataset, then sample (an SRR accession), then one locus from ONE table of putative insertions (columns: SRR identifier, putative insertion locus ID, chromosome, start, end, number of crossings, list of unique crossings, number of reads, gene name). Other tabs: quality-control reports; "Reads at locus, mapped to recipient" (IGV on the human genome, one track per crossing type); "Reads mapped to donor" (IGV on the donor). The diagram `notebooks/reading_window.png` lays the read-pair types along Human | Donor | Human. For the owner the heart of the site is: for each putative insertion, **show me the reads**.

How to judge the work: can a biologist who has never seen the page answer, within a minute, "is there a gene transfer here, where, and show me the evidence?" Does every number that leads to a list open exactly that many rows? Is anything dropped silently? (What is not on the first pages must stay reachable.)

Words you will meet. *Donor*: the virus or transposon looked for. *Recipient*: human hg38. *Putative insertion*: one place in the human genome where reads suggest that donor DNA is built in; one table row. *Read pair that crosses* (the owner's old word was "crossing"): a pair whose reads together match both genomes. *Chimeric read*: one read that runs from human straight into the donor. *Hybrid pair*: one mate on human, the other on the donor. *Join*: the base where the two genomes meet. *Evidence*: four levels, Confirmed, Probable, Possible, Weak (`tier` 1 to 4 in the data; an insertion that chance explains is Weak whatever its tier).

## What was done

### The owner's bug and its cause

The old page kept its filters in three places that did not know of each other: a hidden donor choice (and a "show weaker calls" switch), remembered from page to page and used by the menu, the headings and the donor buttons; the evidence level in the page address, used only by the table; and the Overview's counts by level, which used neither. The two HIV-1 insertions are *probable*. The donor button counted "HIV-1", the table showed "HIV-1 **and** confirmed", nothing on screen said so, and the empty table gave no way out. The old Samples page had the same fault (it said 7 where its list had 5). The agent reproduced both on the old page.

### What stops it coming back (design rules: keep them)

- **The page address is the only filter.** Nothing else decides what a list shows. Fields: `tier`, `donor` (also `virus`), `sample`, `chr`, `where`, `gene`, `region`, `caution`, `shared`, `q` (the old forms `weaker=1`, `flags=1`, `multi=1` still read). What the chips show as chosen is read from the address.
- **One function picks the rows: `select()` in `wallaby/site/js/11-filter.js`.** A number that counts insertions is made by `count()`, the length of what `select()` returns for the filter of the list the number leads to; the link is made by `listHref()` from the same filter. A number, its list and what is marked as chosen cannot disagree.
- **An insertion has one evidence level everywhere.** What one sample's own reads would give is shown as extra information and never counts.
- **No empty dead end:** an empty list says why and has a button to what exists ("0 confirmed for HIV-1. Show 2 probable").
- **Old addresses still work** (`MOVED` in `wallaby/site/app.js`).
- **Two checks fail if the fault returns:** the test `test_what_a_list_shows_is_remembered_nowhere_but_in_the_address` in `tests/test_report.py` and the in-page self-check (see "How to work"). A second test, `test_the_template_asks_only_for_what_every_writer_gives`, keeps `wallaby/site/index.html` to the slots `write_page` fills (`title`, `headline`, `summary`, `prelude`, `style`, `script`, `data`).
- Colours carry meaning and nothing else uses them: blue is human DNA, orange is donor DNA, a four-step violet scale is strength of evidence. Type scale 14 16 19 25 33; space scale 4 8 12 16 24 32 48 64. One stylesheet; light and dark with `light-dark()`. No external resources.

### The new structure

The path is: table of insertions, click a row, reads graph. The menu is **Insertions, Reads, Samples, Quality, Donors, More** (it was eight entries: Overview, Insertions, Samples, Genes, Donor, Screen, Library, Run).

- **Insertions** (first page, `#/insertions`): one sentence ("7 putative insertions in 2 of 2 samples"), a three-line guide that folds away, filter chips (Evidence, Donor), two menus (sample, chromosome), a search field, "More filters", then ONE table in the owner's columns (sample, locus ID, chromosome, start, end, read pairs that cross, gene, donor, evidence) with a "See reads" link on every row. Below it: "Not in this table: N more places" (places whose reads fit several places in human; not counted as insertions).
- **Reads** (menu) or any row (`#/insertion/<id>`): the verdict in plain words, then the reads graph as the largest thing on the page, then the numbers and links ("From here": the sample's quality page, the sample, the donor, the gene, "Copy the place for IGV"); the reasons, the joins, the samples, the genes and the place on the donor fold out underneath. The `Reads` menu entry opens the insertion looked at last, or else the first row of the list (`drawBar()` in `app.js`). Previous and Next walk the list.
- **Samples** (`#/samples`, `#/sample/<name>`): what each sample holds; insertions seen in several samples; the matrix.
- **Quality** (`#/quality`, `#/quality/<sample>`): all samples in one table, and one page per sample with the owner's three parts: reads as sequenced, mapped to donor, mapped to human.
- **Donors** (`#/donors`, `#/donor/<name>`, `#/donors/samples`): each donor with its genes, joins, read depth, insertions and bases; "All that were looked for" lists the whole library; "Every donor in every sample" is the old Screen.
- **More:** Genes hit (`#/genes`), Along the chromosomes (`#/genome`), The run and the machine (`#/run`), Words and evidence levels (`#/help`; terms with a dotted underline explain themselves in place), Check the numbers (`#/check`), and the Colours switch (system, light, dark). `#/places` and `#/place/<key>` hold the places that are not counted.
- Cut on purpose: grouping the table by donor, sample or gene (sort a column, or use the pages); the trail of visited pages; a colour for each virus; the remembered donor and "weaker calls" switch. Every field of `results.json` that the old page read is still read.

### The reads graph

`wallaby/site/js/35-reads.js` (the largest module). One row per read pair, laid out Human | Donor | Human; arrows point the way each read was sequenced, blue for human, orange for donor; a read that changes colour crosses the join. Groups: Chimeric reads, Hybrid pairs, Both reads on human (one also matches the donor), Both reads on the donor (one also matches human). A legend sits under it. Four views of the same reads: Across the insertion; Reads at locus: human; Reads mapped to donor: (the virus); As a table. Demo: `#/insertion/2013` in `outputs/overnight_screen/out/index.html` (HIV-1 in PGK1; probably the laboratory vector, see `docs/assessment.md`: it is only the demo page).

What it cannot show, because `results.json` does not hold it (the page says so where it matters): which mate is R1; the bases, mismatches and gaps of each read; the human bases around the join. At most 600 read pairs of one place are stored (`shown_pairs` in `wallaby/loci.py`); the page then says "600 of its 2,785 read pairs are here". What a true IGV-style view would need from the pipeline, with the function where each thing is lost today, is in `outputs/website_redo/NOTES.md` section 5. The first four items (R1 or R2, donor sequence name, mapping quality, matches on other chromosomes) cost a few bytes per match.

### One change outside the page

`keep_reads` in `wallaby/results.py` decides which places keep their read pairs in `results.json`. It used to keep those of the 300 places with the highest score; with 34 samples only 34 of 119 confirmed and probable insertions would have had a graph. It now keeps those of the insertions first, in rank order, and of every confirmed or probable one, however many (four tests in `tests/test_results.py`). It changes what can be drawn, not what is found or how it is ranked. Side effect: `fragment_recall` in `wallaby/score.py` (simulated runs only) can come out higher for runs with more than 300 places.

## Verification status

Checked, with evidence:

- The redo agent's self-check in a browser, final code: real two samples (2,041 insertions) 20,000 pages, 496,875 numbers, 471,784 followed to their list, 0 wrong; the 34-sample fixture 3,000 pages, 105,587 numbers, 77,878 followed, 0 wrong; 14 made-up runs 3,976 pages, 0 wrong.
- The previous session, 2026-12-23 about 16:00 to 16:20, on the final pages served over http: the self-check again on the overnight page (`await wallabyCheck({ most: 1500 })` gave `ok: true`, 32,971 numbers, 28,907 followed, `problems: []`, 13 s). All 16 routes tried drew in 1 to 8 ms with no console errors (`#/insertions`, `#/insertion/2013`, `#/insertion/594`, `#/samples`, `#/sample/SRR2086429`, `#/quality`, `#/quality/SRR18286498`, `#/donors`, `#/donors/samples`, `#/genes`, `#/genome`, `#/run`, `#/help`, `#/check`, an old-style `#/insertions?tier=1&virus=HIV-1`, and an unknown address). The first page and an insertion page were looked at in the dark theme at 1211 by 908, and an insertion page at 375 by 812: the layout stacks, nothing scrolls sideways, the graph is legible. The first page and the other pages were not looked at on a phone.
- `node --check` passes for all 19 script files and for them joined as one ES module (the way `report.py` joins them): no Docker needed.
- Rebuilding with the host's Python 3.14 (`python3.14`, no Docker, 0.5 to 0.7 s a page): the rebuilt pages equal the existing pages in every byte except the compressed data blob. The text before and after the blob is identical and the decoded data is identical (SHA-256 of the decoded overnight data is `56d4a6ae...`, the same as `results.json`). The blob differs only because Python 3.14 on Windows bundles zlib-ng, whose compressed bytes differ from the zlib that built the existing pages. The sources in the rescue pack rebuild the same page as the working tree.
- Python tests, run in the engine container: `tests/test_report.py` and `tests/test_results.py` 83 passed, 1 skipped (it needs Node, absent from the image); with `tests/test_rank.py` and `tests/test_multivirus.py` 109 passed, 1 skipped.
- Numbers on the final pages (2026-12-23): overnight page 7 putative insertions (4 confirmed, 3 probable; 811 possible, 1,223 weak; 2,041 insertions in all, 2,499 per-sample places) in 2 of 2 samples, donors kshv 4, HIV-1 2, hhv6a 1. The `virus_wgs` page: 5 putative insertions in 7 of 32 samples (hpv18 4, hadv5 1; 395 insertions in all, 592 per-sample places).

Not checked, or only partly:

- **The owner's judgement.**
- The **full test suite** has not been run since the redo finished. Last full run, before the agent finished: 322 passed, 1 failed (an in-progress rewrite of `tests/test_report.py`), 2 skipped. The tests that start aligners (`tests/test_run.py`, `tests/test_pipeline.py` and others) were not run by the redo agent.
- The **light theme**, print layout, other browsers and real touch devices were not looked at (the browser pane followed the system's dark mode).
- The **live view of a running engine** with this build: the redo agent tried a made-up run; the real run was stopped before it used the new site. The first resumed run is the real test (see open item 1).
- The speed on a busy machine: 0.2 s for the two-sample page (2.3 MB) and about 1 s for the 34-sample fixture (5.3 MB) on a quiet machine; the redo agent saw up to two minutes for the fixture while other jobs filled the CPU.

## Where everything is

Website sources, `wallaby/site/`. `report.py` joins `js/*.js` in the order of their names, then `app.js`, into one `<script type="module">`, so the files share one scope:

- `index.html`: the template: slots, the top bar (Insertions, Reads, Samples, Quality, Donors, More, search), the live-run banner, the footer.
- `style.css`: all styles and the colour and type tokens.
- `app.js`: the router (`VIEWS`, `MOVED`, `parseHash`, `render`), the top bar and its More menu, search, keys, and the live-run following (`follow`, `poll`, `paintStatus`). Joined last.
- `js/00-core.js` DOM helpers, numbers and words, tooltips, icons, what the page remembers; `js/10-model.js` the results document and what is worked out from it once; `js/11-filter.js` the one filter (`select`, `count`, `listHref`); `js/12-search.js` the search box; `js/20-ui.js` shared parts (evidence mark, counted links, chips, menus, tables, folds, notices); `js/30-charts.js` run-wide charts; `js/31-donor.js` charts along a genome; `js/35-reads.js` the reads graph; `js/40-insertions.js` the first page; `js/42-insertion.js` one insertion; `js/43-samples.js`; `js/44-quality.js`; `js/45-genes.js`; `js/46-donors.js`; `js/47-sequence.js` the donor sequence viewer (draws only the lines in view); `js/48-run.js` the run and the machine; `js/49-help.js` words and evidence levels; `js/90-check.js` the self-check (`window.wallabyCheck`).

Python and docs:

- `wallaby/report.py`: `write_page(results, path)`: fills the template (the results go in compressed and base64) and writes the answer as plain HTML ahead of the script (the "prelude"), with `data-plain="tier=1"` marks that a test holds against `results.json`. Standard library only (a test enforces it); it needs Python 3.12 or later (it nests quotes inside f-strings). `wallaby/results.py`: writes `results.json`, including `keep_reads`. `docs/results-format.md`: the schema (version 3).
- `tests/test_report.py` (about 40 KB: the page's contract, 14 made-up scenes, the real two samples, the 34-sample fixture) and `tests/test_results.py`. `tests/test_report.py` imports `tools/make_fixture.py` (lines 33 to 39), which in turn needs the engine modules; the page tests therefore run only in a full checkout of the project, not on the website files alone.
- `outputs/website_redo/`: `NOTES.md` (the redo agent's own account: read it); `backup-original/` (the pristine files from before the redo; keep it); `baseline/` (the old page built from the real data, to compare); `work/` (a copy of the real results of two genomes and the page built from them; the real-data tests read `work/results.json`); `scale/` (`make_scale.py` makes a 34-sample made-up `results.json` from the two real samples; its page carries a "Not real results" banner; the scale test reads `scale/results.json`). The real-data tests skip when these files are absent.
- `tools/serve-outputs.mjs`: a small read-only Node server for `outputs/` on 127.0.0.1, so a browser tool can read the pages while Docker is off (new on 2026-12-23; tested).
- The owner's 2021 tool and diagram are in git: `dash/igv.py`, `notebooks/reading_window.png`.
- The brief given to the redo agent and its final report are in the rescue pack (`evidence/website-agent-brief.js`, `evidence/website-agent-run.json`). The agent's whole transcript (46 MB) is in the Claude session folder under `subagents\workflows\wf_a9f306c3-cf0\`.

## Open items, in order

1. **A stopped run still looks like a running one.** Serve `outputs/` and open `/virus_wgs/out/index.html`: the banner reads "Running · 7 of 32 samples done. SRR5009881 evidence for 26:30, ... SRR4340311 scanning (270 of 855 slices decoded), and 22 more", and after eight seconds "No news from the run for 50 s. It may have stopped." But the run was stopped at 07:36 and `status.json` has been silent since. `paintStatus()` in `wallaby/site/app.js` always writes the label "Running"; its `quiet` test counts seconds since the page was loaded (`performance.now() - changed > 8000`), so the count starts again at every page load. `status.json` carries `time` (epoch seconds, the engine's clock; here 07:36:07) and `started`. Compare `Date.now() / 1000 - status.time` (allow a minute or two for clocks), say "Stopped? Last news 8 h 40 min ago (07:36)", change the label, stop the pulse, and keep polling in case the run resumes. This is the owner's own kind of complaint (the page says one thing and the facts say another); the first resumed run will show it live. A copy of the stale `status.json` is in the rescue pack (`data/virus_wgs/status.json`) to reproduce with.
2. **The first screen is still heavy.** At 1211 by 908 the table header sits at the very bottom edge: above it come the heading and meta line, the three-step guide, two rows of chips, two menus plus the search field, and "More filters". The guide's folded state is already remembered (`remember: "how"` in `js/40-insertions.js:138`, stored in localStorage by `fold()` in `js/20-ui.js`); only the first-visit default is open (`open: innerWidth > 760`). Candidates to show the owner, not decisions: start it folded; move the sample and chromosome menus under "More filters"; tighten the spacing. Their first complaint was "too much information".
3. **Show the owner the pages** (first page, one insertion, the phone view) and take their reaction in their words before redesigning anything.
4. **`README.md` describes the old page** (Screen, Overview, "Views, all in the one file"). `outputs/website_redo/NOTES.md` section 8 has replacement text ready to paste.
5. **Move the notes and the test data somewhere git keeps.** `outputs/website_redo/NOTES.md` is ignored by git; copy it into `docs/`. The real-data tests read ignored files and skip without them; a small real fixture in `tests/` would make them run on a fresh copy.
6. Light theme, print, and the live view of a running engine still need a look.
7. Small, for the owner to judge: the insertion picker shows the join base (`breakpoint.recipient`; locus 18: `chr1:5,813,658`) while the table's Start and End are the region the reads cover (5,813,608 to 5,813,743): both are right, but the picker does not say which it is. Donor chips read `kshv` and `hhv6a` in lower case next to `HIV-1` (the names come from the library). On a phone the sticky header takes about 95 px of the 812, and the four graph views sit in a scrolling strip (343 px visible of 660) with no hint.
8. Needs the pipeline, not the page: R1 and R2 labels, bases and mismatches; one line of description for each sample (the dataset files have notes that `results.json` does not carry).

## How to work with it

Tools on this PC (checked 2026-12-23): Node v24.20.0 (`node`, on PATH); Python 3.14.6 as `python3.14` (installed by `uv`, at `C:\Users\gaming\.local\bin`; plain `python` and `python3` are Windows Store stubs and do not work); Docker is installed but Docker Desktop is stopped.

**See a page.** A person can open `outputs\overnight_screen\out\index.html` in a browser by double click: it works without a server (only the live view of a running engine needs http). An agent with a browser tool usually needs http. Serve `outputs/` read-only on the loopback address, and **write the process id down at once**: variables do not survive between shell calls, and the PC runs a dozen other `node` processes (other tools and sessions), so never stop one by name.

```powershell
# from the repository root
$server = Start-Process node -ArgumentList 'tools\serve-outputs.mjs','8770','outputs' -WindowStyle Hidden -PassThru
$server.Id | Set-Content "$env:TEMP\wallaby-serve.pid"      # keep this
# open http://127.0.0.1:8770/overnight_screen/out/index.html#/insertion/2013 in the browser
Stop-Process -Id ([int](Get-Content "$env:TEMP\wallaby-serve.pid"))     # when done
```

Port 8770 is also used by the Docker container `wallaby-static` when Docker runs (`docker start wallaby-static`); do not run both.

**Rebuild a page** after editing `wallaby/site/`, `report.py` or `results.py` (writes `index.html` beside the `results.json` of the folder; keep `index.previous.html`, it is the old design). Without Docker, with the host's Python (0.5 to 0.7 s):

```powershell
python3.14 -c "import json; from wallaby.report import write_page; write_page(json.load(open('outputs/overnight_screen/out/results.json', encoding='utf-8')), 'outputs/overnight_screen/out/index.html')"
```

(run from the repository root; `wallaby` is a namespace package, so no install is needed). With Docker, the same as `wallaby report`:

```powershell
docker run --rm --memory 3g -v "C:/Users/gaming/programming/wallaby:/wallaby" -w /wallaby dformoso/wallaby-engine:2026.12 report outputs/overnight_screen/out
```

The same for `outputs/virus_wgs/out`, or `outputs/website_redo/scale` for the 34-sample fixture. In Git Bash put `MSYS_NO_PATHCONV=1` in front of docker commands.

**Check the script's syntax without Docker** (silence means fine):

```powershell
$files = @(Get-ChildItem wallaby\site\js -Filter *.js | Sort-Object Name | ForEach-Object { $_.FullName }) + (Resolve-Path wallaby\site\app.js).Path
$joined = ($files | ForEach-Object { [IO.File]::ReadAllText($_, [Text.Encoding]::UTF8) }) -join "`n"
[IO.File]::WriteAllText("$env:TEMP\wallaby-page.mjs", $joined, (New-Object Text.UTF8Encoding($false)))
node --check "$env:TEMP\wallaby-page.mjs"
```

**Page tests** (about 20 s, in the engine image, so Docker is needed; they also need the real results in `outputs/website_redo/work/` and the fixture in `outputs/website_redo/scale/`, or those tests skip):

```powershell
docker run --rm --memory 3g -v "C:/Users/gaming/programming/wallaby:/wallaby" -w /wallaby --entrypoint python dformoso/wallaby-engine:2026.12 -m pytest tests/test_report.py tests/test_results.py -q
```

They compare the numbers written into the plain HTML with `results.json` for all made-up scenes, the real two samples and the 34-sample fixture. **The self-check in the page:** More, "Check the numbers" (`#/check`), or in the browser console `await wallabyCheck({ most: 20000 })`; it returns `{ ok, pages, numbers, followed, ..., problems: [] }` and follows every number on the page to the list it opens. Run it after any change to lists, counts or links. **The 34-sample fixture:** `outputs/website_redo/scale/make_scale.py` (run in the container like the tests, with that path in place of `-m pytest ...`), then `report outputs/website_redo/scale`.

**Rules for editing:**

- The engine reads `wallaby/site/` every time a run writes its page (after every finished sample). While a run is in progress, a half-edited file breaks the live page. To work on the site during a run, **freeze a copy of the current `wallaby/site`** and give the run that copy: `Copy-Item wallaby\site C:\path\frozen-site -Recurse`, then `$env:WALLABY_SITE = 'C:\path\frozen-site'` before `.\wallaby.ps1 run ...` (`wallaby.ps1` mounts it read-only at `/wallaby/wallaby/site`). Do NOT use `outputs/website_redo/backup-original`: that is the OLD design (the stopped run was started with it, which is why `outputs/virus_wgs/out` needed a manual rebuild with the new design on 2026-12-23).
- Keep the one-file, no-network property (a test checks it) and the page size reasonable. A new field of `results.json` must be optional, documented in `docs/results-format.md` and covered by a test.
- Add a new page to `VIEWS` in `app.js`; `test_every_view_the_router_names_is_written` checks the names.

## Sharp edges and open questions

- Nothing of the website is in git. `git clean -fd` would delete `wallaby/site/` (see the master handover for the hazards and the rescue pack).
- The website is a one-file bundle of about 330 KB of script plus the compressed results; a results file of 30,000 insertions (the `--full` fixture) was not tested by the previous session beyond the 34-sample fixture (10,553 insertions, 5.3 MB page).
- `outputs/virus_wgs/out/index.html` was built from `results.json` written at 07:10:59; samples finished between 07:10 and 07:36 may be missing until the run resumes and writes again (unverified which).
- Questions for the owner: is the new first page what they wanted? (open items 2 and 3); should the README be updated now (item 4)?
