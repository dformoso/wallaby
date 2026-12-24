# The results website (wallaby/site and wallaby/report.py)

## What this is and its state

A run of the engine writes `results.json`; `wallaby/report.py` turns it into **one self-contained web page**, `index.html` (no server, no network, no external fonts or scripts). The page holds the whole of `results.json` in its packed form (`wallaby/pack.py`: columns, shared texts; see "Data diet" below), gzip, then base64, and draws it in the browser. The sources of the page are in `wallaby/site/` (21 files, 371 KB). "The website" means that page and those sources.

On 2026-12-23 the owner found the old page hard to read, could not find the reads graph, and found a bug (the page said "2 found" and the list behind it was empty). One Opus 5.6 agent at maximum effort redid the website that morning (workflow run `wf_a9f306c3-cf0`, 2 h 10 min, 468 tool calls, finished about 07:58). The previous session checked it. On the evening of 2026-12-23 a second pass closed the open items that did not need the owner (`docs/website-redo.md`, "What changed after the redo"). State after it:

- The redesign is finished and built into both real pages: `outputs/overnight_screen/out/index.html` (two real genomes) and `outputs/virus_wgs/out/index.html` (7 of 32 samples; the run is paused).
- The previous session has no word from the owner about whether the new page works for them. Treat it as unreviewed by the owner.
- The site is in git on branch `rewrite-2026-12` (20ff268); the second pass is on top of it.
- What is left is in the section "Open items" below: mostly the owner's judgement.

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

- **The page address is the only filter.** Nothing else decides what a list shows. Fields: `tier`, `donor` (also `virus`), `sample`, `chr`, `where`, `gene`, `region`, `caution`, `shared`, `q`, and `order` (`engine`: the engine's own order instead of the checks'; it keeps every row), and on an insertion `copies=1` (draw every copy of a read pair) and `weak=show|hide` (the band of weak reads) (the old forms `weaker=1`, `flags=1`, `multi=1` still read). What the chips show as chosen is read from the address.
- **One function picks the rows: `select()` in `wallaby/site/js/11-filter.js`.** A number that counts insertions is made by `count()`, the length of what `select()` returns for the filter of the list the number leads to; the link is made by `listHref()` from the same filter. A number, its list and what is marked as chosen cannot disagree.
- **An insertion has one evidence level everywhere.** What one sample's own reads would give is shown as extra information and never counts.
- **No empty dead end:** an empty list says why and has a button to what exists ("0 confirmed for HIV-1. Show 2 probable").
- **Old addresses still work** (`MOVED` in `wallaby/site/app.js`).
- **Two checks fail if the fault returns:** the test `test_what_a_list_shows_is_remembered_nowhere_but_in_the_address` in `tests/test_report.py` and the in-page self-check (see "How to work"). A second test, `test_the_template_asks_only_for_what_every_writer_gives`, keeps `wallaby/site/index.html` to the slots `write_page` fills (`title`, `headline`, `summary`, `prelude`, `style`, `script`, `data`).
- Colours carry meaning and nothing else uses them: blue is human DNA, orange is donor DNA, a four-step violet scale is strength of evidence. Type scale 14 16 19 25 33; space scale 4 8 12 16 24 32 48 64. One stylesheet; light and dark with `light-dark()`. No external resources.

### The new structure

The path is: table of insertions, click a row, reads graph. The menu is **Insertions, Reads, Samples, Quality, Donors, More** (it was eight entries: Overview, Insertions, Samples, Genes, Donor, Screen, Library, Run).

- **Insertions** (first page, `#/insertions`): one sentence ("7 putative insertions in 2 of 2 samples"), a three-line guide that starts folded, filter chips (Evidence, Donor), "More filters" (sample, chromosome, place in a gene, cautions, genes to watch) beside a search field, then ONE table in the owner's columns (sample, locus ID, chromosome, start, end, read pairs that cross, gene, donor, evidence) with a "See reads" link on every row. Below it: "Not in this table: N more places" (places whose reads fit several places in human; not counted as insertions).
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

## 2026-12-24: data diet, the reads graph, the ranking checklist

Done by one Sonnet 5.5 agent (an Opus 5.6 agent was stopped by the biosafety flag) on branch `worktree-wf_451504b3-6c3-2` (three commits), then checked by three reviewers and repaired in a fourth commit; the numbers are in the commit messages and in the lead's report.

**Data diet.** `results.json` of 42 samples was 85.4 MB and the page 13.8 MB; a browser cannot read a text over 512 MB, so the page stopped near 190 samples. Now `wallaby/pack.py` writes the same findings as columns (the format is in `docs/results-format.md`, "The packed form"); `write_page` carries them and a run writes `results.page.json` beside `results.json` (the live page reads that, or `results.json` for a run that does not write it). `js/05-pack.js` reads them: each insertion and place is a small object with its numbers, and its joins, reasons, cautions, gene models, reads and each sample's share are made from the columns when first asked for (`lazy`, `memo`). Measured on the real 42 samples: `results.page.json` 16.7 MB (5.1 times smaller), page 5.2 MB (2.7 times: genes, joins and reads are information, not repetition); first view 0.5 to 0.6 s in the browser (0.73 s before, as the agent measured it; a reviewer who timed only the load in Node found the old and the new form about equal at 42 samples and 10% apart at 100, so the gain is mostly size and memory: a quarter less memory at 42 samples, a third less at 100); 300 samples made by repeating the 42 (scratch only; the copies share their texts and genes, so a real 300 is estimated at 15 to 17 MB of page) open in 2.6 to 5 s with about 1 GB of heap, where the old form could not be read at all (555 MB of text, over the 537 MB that a browser can hold as a string, which it reaches at about 260 samples). At load the page makes, for every insertion, its numbers, its best join and the light checklist (0.6 s for 16,691 insertions, in proportion to their number); the rest (the other joins, the reasons and cautions in words, the gene models, each sample's share, the reads of a place) only when it is asked for. Checks: `node tools/check-pack.mjs results.json` (the page's reader against the document, every field of every row), `tests/test_pack.py`, and `wallabyCheck({ most: 1500 })` on the real and on the synthetic pages (`problems: []`). A made-up document of N samples: `outputs/diet/` was scratch and is not kept; repeat the real samples under new names.
Things to know: the exons of a gene are kept as the stretches they cover; `genes` and `donor_junctions` are not stored (made again when asked); `report.write_page` first unpacks a packed document, so it takes either form; `pack()` leaves what it cannot read as it is (a caution with a field besides `code` and `text`, a place that two insertions name wrongly) and the page reads that too. `results.write` packs the document and writes `results.page.json`, which costs a run 3.6 s at 42 samples and 23 s at 300 on each write (the engine's findings and its other files are unchanged, byte for byte); `write_page` asks `pack(results, reuse=True)` for the form that `results.write` has just made, once (a document is otherwise packed anew each time, so a document changed in place is never written from a stale form). When a write cannot pack, the `results.page.json` of an earlier write is removed, and the page of a run in progress reads `results.json`. **`pack.py` and `site/js/05-pack.js` belong together**: a copy of `site/` that is kept for a run (`WALLABY_SITE`) from before this change cannot read the packed form, so `write_page` gives it the whole document (it looks for `function inflate` in the script); the page refuses a packed form that is not the one it reads (`pack.v`).

**The reads graph** (`js/35-reads.js`, the block in `js/42-insertion.js`). One row per read pair; only pairs that are the same to the base and the strand (`copyKey`) are one row with a badge, `×N`, which opens them (`copies=1` draws every copy). Weak pairs (`weakness()`: fits other places too, a match under 35 bases (at the join, for a read that crosses it), a match of the pair that does not lie next to the join) are one band at the bottom, closed unless nothing else is there (`weak=show|hide`). A long list is cut at 40 rows for the strong rows and, on its own, at 40 for the band when it is open, so that an open band is never empty, and the foot names the kinds of rows that the cut leaves out. The header says N read pairs, M distinct (the pairs that are not exact copies of another; it is the page's count, whereas the engine's `fragments`, in "The numbers", are counted from where the matches start). The pop-up names the one read that crosses the join; the results do not say which read a match belongs to, and it says so. Where the stored matches of a crossing read fit together in more than one way (1,453 of 7,728 in the real data) it says that too and gives no lengths, and such a read is weak if any of the ways reaches under 35 bases. The engine's `fragments` counts pairs that start at the same places once (`evidence.py`: `fragment` is the sorted start of every primary match), so identical pairs are one fragment; a place with thousands of fragments and a few split reads has thousands of different molecules whose donor side is one repeated stretch.

**The ranking checklist** (`js/13-checks.js`; `prepare()` in `js/10-model.js`). Eight checks on numbers that the page shows (join read through by 2 or more split fragments; reach 35 or more into both genomes; split reads 1 in 10 of the fragments; 2 or more distinct pairs and, with no join read through, 3 or more on 35 or more bases of the donor from the stored reads; shared bases 10 or fewer; two ends 25 apart or less; chance; not mitochondrial, not an element of another species that is no tool for human cells, not low uniqueness), and a bonus (an LTR end of the donor). A check that cannot apply (the gap with one end) or that the results cannot answer (the reach of a join, when it was not kept; the fragments; the pairs of a call with no join whose reads are not stored) is not counted, and says "not known". A failed check shows as a caution chip where one fits it, through `v.flags` (so counts, filters and the self-check see it): the engine's own chips cover a join not read through, and the page adds short overhang on either side, few split reads, pairs on one stretch, recurs like a repeat, mitochondrial, another species' element, long shared bases and ends far apart; the table in the fold is the whole record, and no call of the real 42 samples has a failed check and no chip. The default order: reads kept first, a join read through before pairs alone (a call with no join has three checks that cannot apply to it, so counting failures alone put it above calls with a join that passed as many), the fewest failed checks, the engine's level, the LTR bonus, the fragments, the engine's rank; `order=engine` is the engine's. Shown as a fingerprint column (the "How to read this page" fold and the column's title say what the marks mean), a line under the verdict with the place by the checks and the way to the fold "How this rank is made", and columns of the CSV (the fingerprint there is written in letters, P F and a dot, since a sheet takes a leading + or - for a formula; `place_by_checks` is the place among all insertions in the page's order). `tools/rank-table.mjs` runs the page's own modules under Node and prints the order (`--accept` is the acceptance of `tests/test_ranking.py`, on `tests/fixtures/top200_results.json.gz`, made by `tests/fixtures/make_top200.py`). Not done: the overview strip and the group matrix; the engine side (study and note per sample, strand and start diversity, keep reads by the new score).

**Review and repair (2026-12-25).** Three reviewers (the page in a browser, the code and the data, the tests and the builds) read the three commits and found one blocking fault and a number of smaller ones; a fourth commit repairs them. The answers to them, in short:

- The band of weak reads opened to nothing when the strong rows filled the 40-row cut (six of the first eleven insertions: #14568, #10408, #10402, #856, #4433, #9740). The strong rows and the band are now cut each on its own; the band says "40 of 343 rows" and the foot names the kinds of rows that the cut leaves out ("Not drawn yet: 175 chimeric, 30 hybrid and 303 weak rows").
- The header counts "600 read pairs, 588 distinct", not "fragments": the engine counts those another way and says so in "The numbers", so one page had two figures under one name. After a click on a `×N` badge the counts of copies are right (they counted the opened rows as distinct before).
- The pop-up: a hybrid pair with one match on each genome says "One read matches human ...; its partner matches ..."; a stretch matched again and again says "matched 11 times" (not `x11`, the badge's own sign); a short match of a pair that crosses no join says "a donor match of only 34 bases"; and where the stored matches of a crossing read fit together in more than one way (19% of the crossing reads of the real run) it says so instead of naming lengths, and the read is weak if any way reaches under 35 bases (7 of the 26,234 stored pairs of the real run changed from strong to weak because of it).
- The order. A join read through now comes before the failed checks. With failures counted first, a call with no join (three checks cannot apply to it) stood above calls with a join that passed as many checks, which the rule of the brief forbids. The first 20 are the same; #16023 stands 41st, #6770 46th (78th before), #1715 96th (91st), #2566 121st (116th), #16021 61st (142nd). The panel says the whole order. A check that the results cannot answer (a join's reach that was not kept, fragments that were not counted, the pairs of a call with no join whose reads are not stored) now "does not apply" and says "not known" instead of failing (1,651 fingerprints of the real run changed, none in the first 144).
- Small things: the focus stays on the band's link and on the copies button after they are used; the table view no longer says "not drawn" of weak reads it lists; the Checks column has a title, "How to read this page" explains the marks, and the verdict says where the insertion stands by its checks, with the way to the fold; the number of split reads near the line is written with a decimal (9.6%, not 10% beside a no); on a phone the join numbers stay inside the picture; the CSV writes the fingerprint in letters (P F .) because a sheet takes a leading + or - for a formula, and `list_position` is now `place_by_checks`; the plain-HTML answer says that it lists in the engine's order.
- Data side: a number of 2^53 or more inside a caution or a reason stays in its text (the page reads numbers as doubles); a caution with a field besides `code` and `text`, or a member that is not a list or a dictionary, leaves the document unpacked instead of losing it; the page refuses another `pack.v`; `results.write` removes an old `results.page.json` when it cannot pack, and `pack(results, reuse=True)` replaces the cache by identity (a document changed in place is packed anew); a copy of `site/` kept from before the packed form gets the whole document; the live page tries `results.page.json` first at every poll and `results.json` for that poll only when it is missing or unreadable.
- Not done, and the owner's to decide: #1715 still draws 598 distinct rows, 370 distinct places on human among them, that differ only by a few bases of the repeated 20-base KSHV stretch (the owner's rule merges only exact copies; grouping rows that share their human mate, or saying how many places there are, is a choice); the engine's level stays beside a graph that says "No strong reads" (9 of 41 confirmed insertions of the default list, 88 of 101 probable): the levels are the engine's and were not to change; four design points of `13-checks.js` that none of the reviewers called a fault (an LTR is read from the start of the donor's sequence, which is right for the HIV-1 reference only; `joined` fails when the second end has one split fragment although the best join has two; the Samples page still sorts by the engine's rank; ten of the first 20 are HTLV-1 calls of one sample).

## Verification status

Checked, with evidence:

- The redo agent's self-check in a browser, final code: real two samples (2,041 insertions) 20,000 pages, 496,875 numbers, 471,784 followed to their list, 0 wrong; the 34-sample fixture 3,000 pages, 105,587 numbers, 77,878 followed, 0 wrong; 14 made-up runs 3,976 pages, 0 wrong.
- The previous session, 2026-12-23 about 16:00 to 16:20, on the final pages served over http: the self-check again on the overnight page (`await wallabyCheck({ most: 1500 })` gave `ok: true`, 32,971 numbers, 28,907 followed, `problems: []`, 13 s). All 16 routes tried drew in 1 to 8 ms with no console errors (`#/insertions`, `#/insertion/2013`, `#/insertion/594`, `#/samples`, `#/sample/SRR2086429`, `#/quality`, `#/quality/SRR18286498`, `#/donors`, `#/donors/samples`, `#/genes`, `#/genome`, `#/run`, `#/help`, `#/check`, an old-style `#/insertions?tier=1&virus=HIV-1`, and an unknown address). The first page and an insertion page were looked at in the dark theme at 1211 by 908, and an insertion page at 375 by 812: the layout stacks, nothing scrolls sideways, the graph is legible. The first page and the other pages were not looked at on a phone.
- `node --check` passes for all 19 script files and for them joined as one ES module (the way `report.py` joins them): no Docker needed.
- Rebuilding with the host's Python 3.14 (`python3.14`, no Docker, 0.5 to 0.7 s a page): the rebuilt pages equal the existing pages in every byte except the compressed data blob. The text before and after the blob is identical and the decoded data is identical (SHA-256 of the decoded overnight data is `56d4a6ae...`, the same as `results.json`). The blob differs only because Python 3.14 on Windows bundles zlib-ng, whose compressed bytes differ from the zlib that built the existing pages. The sources in the rescue pack rebuild the same page as the working tree.
- Python tests, run in the engine container: `tests/test_report.py` and `tests/test_results.py` 83 passed, 1 skipped (it needs Node, absent from the image); with `tests/test_rank.py` and `tests/test_multivirus.py` 109 passed, 1 skipped.
- Numbers on the final pages (2026-12-23): overnight page 7 putative insertions (4 confirmed, 3 probable; 811 possible, 1,223 weak; 2,041 insertions in all, 2,499 per-sample places) in 2 of 2 samples, donors kshv 4, HIV-1 2, hhv6a 1. The `virus_wgs` page: 5 putative insertions in 7 of 32 samples (hpv18 4, hadv5 1; 395 insertions in all, 592 per-sample places).

After the second pass (2026-12-23 evening, final pages, served over http in the built-in browser):

- Self-check, `wallabyCheck({ most: 1500 })`, `problems: []` on each: overnight 41,763 numbers, 28,771 followed (the same at 1211 and at 375 px wide); `virus_wgs` 34,728 and 22,953; the 34-sample fixture 61,711 and 34,367. There are more numbers than before because the check now looks inside "More filters".
- First screen, bottom of the table's header: 483 px at 1211 by 908 (5 rows visible) and at 1366 by 768 (4 rows); `virus_wgs`, with its banner, 540 px at 1211 by 908.
- `virus_wgs` says "Stopped? 7 of 32 samples done. Last news 13 h 41 min ago (07:36)". With `status.json` answers altered in the browser it went back to "Running" when the time moved on, and stayed there with a clock 15 minutes off.
- Light theme: every text of 13 pages and views, folds open, has a contrast of 4.5 or more. 15 routes at desktop and 16 at phone width: none failed to draw or scrolls sideways; no console errors.
- Print: the print rules were applied to the screen (white paper from the dark theme, folds drawn, graphs at paper width); on the first page, two insertion pages and Donors nothing is wider than the paper. Nothing was sent to a printer or a PDF.
- Tests in the engine image: `tests/test_report.py` and `tests/test_results.py` 86 passed, 1 skipped (Node). Without `outputs/website_redo` the page tests still pass, on `tests/fixtures/real_results.json`; only the 34-sample test skips too.

After the repair of 2026-12-25 (the branch's fourth commit):

- The full suite in the engine image (`docker run ... pytest tests -q`): 409 passed, 22 skipped (the tests that need `node`, which the image does not have, among them the 14 made-up scenes read by the page's reader; `prinseq` and hg38 are not installed here; the 34-sample file is absent), 0 failed.
- On the host, with Node 24: `tools/page-units.mjs`; `tools/rank-table.mjs ... --accept` (`problems: []`) and the other Node tests of `tests/test_ranking.py`; `tools/check-pack.mjs` on the real 42 samples, the two real genomes, the small real fixture and the 14 made-up scenes (0 mismatches each); `node --check` of the joined script.
- In the built-in browser, on a page built from the real 42 samples and served from a scratch folder (`await wallabyCheck({ most: 1500 })`: `ok: true`, 1,500 pages, 57,297 numbers, 36,463 followed, `problems: []`): the band of weak reads opens on #14568, #10408 and #1715; the focus stays on the link that was used; the CSV has 142 rows of 39 columns; at 375 px no join number leaves the picture (#2566, #14568, #16023, #1242, #7329, #10408).
- Not checked after the repair: 100 and 300 samples, a page of the old form, `file://`, and the following of a live run with a real `status.json` (the poll was run against a pretend server, five cases, in `tools/page-units.mjs`).

Not checked, or only partly:

- **The owner's judgement.**
- The **full test suite** has not been run since the redo finished. Last full run, before the agent finished: 322 passed, 1 failed (an in-progress rewrite of `tests/test_report.py`), 2 skipped. The tests that start aligners (`tests/test_run.py`, `tests/test_pipeline.py` and others) were not run by the redo agent.
- **Other browsers, real touch devices and real paper.** A page opened as a file (`file://`) was not opened in the second pass; it does not poll, and that code did not change.
- The **live view of a running engine** with this build: the redo agent tried a made-up run; the real run was stopped before it used the new site. The first resumed run is the real test.
- The speed on a busy machine: 0.2 s for the two-sample page (2.3 MB) and about 1 s for the 34-sample fixture (5.3 MB) on a quiet machine; the redo agent saw up to two minutes for the fixture while other jobs filled the CPU.

## Where everything is

Website sources, `wallaby/site/`. `report.py` joins `js/*.js` in the order of their names, then `app.js`, into one `<script type="module">`, so the files share one scope:

- `js/05-pack.js` (the packed document made into rows) and `js/13-checks.js` (the checklist and the order) are new; the numbers in their names place them among the others.
- `index.html`: the template: slots, the top bar (Insertions, Reads, Samples, Quality, Donors, More, search), the live-run banner, the footer.
- `style.css`: all styles and the colour and type tokens.
- `app.js`: the router (`VIEWS`, `MOVED`, `parseHash`, `render`), the top bar and its More menu, search, keys, and the live-run following (`follow`, `poll`, `paintStatus`). Joined last.
- `js/00-core.js` DOM helpers, numbers and words, tooltips, icons, what the page remembers; `js/10-model.js` the results document and what is worked out from it once; `js/11-filter.js` the one filter (`select`, `count`, `listHref`); `js/12-search.js` the search box; `js/20-ui.js` shared parts (evidence mark, counted links, chips, menus, tables, folds, notices); `js/30-charts.js` run-wide charts; `js/31-donor.js` charts along a genome; `js/35-reads.js` the reads graph; `js/40-insertions.js` the first page; `js/42-insertion.js` one insertion; `js/43-samples.js`; `js/44-quality.js`; `js/45-genes.js`; `js/46-donors.js`; `js/47-sequence.js` the donor sequence viewer (draws only the lines in view); `js/48-run.js` the run and the machine; `js/49-help.js` words and evidence levels; `js/90-check.js` the self-check (`window.wallabyCheck`).

Python and docs:

- `wallaby/report.py`: `write_page(results, path)`: fills the template (the results go in compressed and base64) and writes the answer as plain HTML ahead of the script (the "prelude"), with `data-plain="tier=1"` marks that a test holds against `results.json`. Standard library only (a test enforces it); it needs Python 3.12 or later (it nests quotes inside f-strings). `wallaby/results.py`: writes `results.json`, including `keep_reads`. `docs/results-format.md`: the schema (version 3).
- `tests/test_report.py` (about 40 KB: the page's contract, 14 made-up scenes, the real two samples, the 34-sample fixture) and `tests/test_results.py`. `tests/test_report.py` imports `tools/make_fixture.py` (lines 33 to 39), which in turn needs the engine modules; the page tests therefore run only in a full checkout of the project, not on the website files alone.
- `outputs/website_redo/`: `NOTES.md` (the redo agent's own account: read it); `backup-original/` (the pristine files from before the redo; keep it); `baseline/` (the old page built from the real data, to compare); `work/` (a copy of the real results of two genomes and the page built from them; the real-data tests read `work/results.json`); `scale/` (`make_scale.py` makes a 34-sample made-up `results.json` from the two real samples; its page carries a "Not real results" banner; the scale test reads `scale/results.json`). Without `work/` the real-data test reads `tests/fixtures/real_results.json` (made by `make_real_results.py` beside it); without `scale/` the scale test skips.
- `tools/serve-outputs.mjs`: a small read-only Node server for `outputs/` on 127.0.0.1, so a browser tool can read the pages while Docker is off (new on 2026-12-23; tested).
- The owner's 2021 tool and diagram are in git: `dash/igv.py`, `notebooks/reading_window.png`.
- The brief given to the redo agent and its final report are in the rescue pack (`evidence/website-agent-brief.js`, `evidence/website-agent-run.json`). The agent's whole transcript (46 MB) is in the Claude session folder under `subagents\workflows\wf_a9f306c3-cf0\`.

## Open items, in order

1. **Show the owner the pages** (first page, one insertion, the phone view) and take their reaction in their words before redesigning anything.
2. **Watch the first resumed run** of `virus_wgs`: the banner should go from "Stopped?" to "Running" by itself. If the run is started with a frozen copy of the site, freeze the current one.
3. Print one insertion page to PDF and look at it; try another browser and a real phone.
4. Needs the pipeline, not the page: R1 and R2 labels, bases and mismatches; one line of description for each sample (the dataset files have notes that `results.json` does not carry).

Closed on 2026-12-23 (evening): a stopped run looked like a running one; the heavy first screen; `README.md` described the old page; the notes and the test data were only in ignored folders (now `docs/website-redo.md` and `tests/fixtures/`); the light theme and the print rules; the picker's unnamed coordinate, lower-case virus names, the phone header and the hidden end of the line of views.

## How to work with it

Tools on this PC (checked 2026-12-23): Node v24.20.0 (`node`, on PATH); Python 3.14.6 as `python3.14` (installed by `uv`, at `C:\Users\gaming\.local\bin`; plain `python` and `python3` are Windows Store stubs and do not work); Docker Desktop was started again that evening for a long job: do not stop it.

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

**Page tests** (about 20 s, in the engine image, so Docker is needed; they also need the real results in `outputs/website_redo/work/` and the fixture in `outputs/website_redo/scale/`, or the first falls back to `tests/fixtures/real_results.json` and the second skips):

```powershell
docker run --rm --memory 3g -v "C:/Users/gaming/programming/wallaby:/wallaby" -w /wallaby --entrypoint python dformoso/wallaby-engine:2026.12 -m pytest tests/test_report.py tests/test_results.py -q
```

They compare the numbers written into the plain HTML with `results.json` for all made-up scenes, the real two samples and the 34-sample fixture. **Checks that need Node** (the engine image has none, so these tests skip in Docker: run them on the host, where `node` is on the PATH): `node tools/page-units.mjs` (the reads graph's rules, the order, the poll), `node tools/rank-table.mjs tests/fixtures/top200_results.json.gz --accept` (the ranking's acceptance), `node tools/check-pack.mjs results.json` (the page's reader against every field of a document; also for each made-up scene, in `tests/test_pack.py`); in `tests/`, `test_page_units.py`, `test_ranking.py`, `test_pack.py` and `test_report.py` run them when `node` is there. **The self-check in the page:** More, "Check the numbers" (`#/check`), or in the browser console `await wallabyCheck({ most: 20000 })`; it returns `{ ok, pages, numbers, followed, ..., problems: [] }` and follows every number on the page to the list it opens. Run it after any change to lists, counts or links. **The 34-sample fixture:** `outputs/website_redo/scale/make_scale.py` (run in the container like the tests, with that path in place of `-m pytest ...`), then `report outputs/website_redo/scale`.

**Rules for editing:**

- The engine reads `wallaby/site/` every time a run writes its page (after every finished sample). While a run is in progress, a half-edited file breaks the live page. To work on the site during a run, **freeze a copy of the current `wallaby/site`** and give the run that copy: `Copy-Item wallaby\site C:\path\frozen-site -Recurse`, then `$env:WALLABY_SITE = 'C:\path\frozen-site'` before `.\wallaby.ps1 run ...` (`wallaby.ps1` mounts it read-only at `/wallaby/wallaby/site`). Do NOT use `outputs/website_redo/backup-original`: that is the OLD design (the stopped run was started with it, which is why `outputs/virus_wgs/out` needed a manual rebuild with the new design on 2026-12-23).
- Keep the one-file, no-network property (a test checks it) and the page size reasonable. A new field of `results.json` must be optional, documented in `docs/results-format.md` and covered by a test.
- Add a new page to `VIEWS` in `app.js`; `test_every_view_the_router_names_is_written` checks the names.

## Sharp edges and open questions

- The website is a one-file bundle of about 330 KB of script plus the compressed results; a results file of 30,000 insertions (the `--full` fixture) was not tested by the previous session beyond the 34-sample fixture (10,553 insertions, 5.3 MB page).
- `outputs/virus_wgs/out/index.html` was built from `results.json` written at 07:10:59; samples finished between 07:10 and 07:36 may be missing until the run resumes and writes again (unverified which).
- Questions for the owner: is the new first page what they wanted? (open item 1)
