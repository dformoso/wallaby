# The results page, redone

Open `outputs/overnight_screen/out/index.html` (it needs no server), or serve `outputs/` with `node tools/serve-outputs.mjs 8770 outputs` and open
`http://127.0.0.1:8770/overnight_screen/out/index.html`. The page before this work: `outputs/website_redo/baseline/index.html`. `outputs/` is not in git.

This is the account of the redo, copied from `outputs/website_redo/NOTES.md`; sections 1 to 7 are as written on the morning of 23 December 2026.

## What changed after the redo (23 December 2026, evening)

- **A stopped run says so.** When `status.json` has been silent for more than two minutes the banner reads "Stopped? ... Last news 13 h 41 min ago (07:36)", and the samples it was working on read "stopped? (reading)". The page keeps asking and goes back to "Running" when the run does. It compares the engine's time with the reader's clock only until it has seen that time change; from then on it counts for itself, so a wrong clock does not make a live run look stopped.
- **The table is on the first screen.** The guide starts folded (what the reader chooses is remembered), the sample and chromosome menus are under "More filters", and the search field stands beside it. The table's header ends at 483 px on the two-genome page at 1211 by 908 and at 1366 by 768 (540 px with the banner of a run).
- **Names.** Viruses are written as people write them (KSHV, HHV-6A) although the library calls them kshv and hhv6a: `VIRUS_NAMES` in `js/10-model.js` and in `report.py`, which a test keeps the same. The results, the CSV and the engine's own sentences on the help page keep the library's name; addresses and searches understand both.
- **One insertion.** The menu that jumps between insertions says "join at chr5:161,246,409" ("about" and the region when the join is not known). On a phone an arrow at the edge of the line of views says that it scrolls, and scrolls it.
- **Phone header.** Only the line of pages stays in view while scrolling (45 px instead of 95).
- **Print.** Always ink on white, also from the dark theme; every fold is drawn and the graphs are made again at the width of the paper.
- **The check of the numbers** also looks inside "More filters", although it is closed.
- **Tests** read `tests/fixtures/real_results.json`, a small part of the real results, when `outputs/website_redo/work` is absent.

## 1. What was wrong

### "It says 2 found, then I go there and there's none"

Two ways to get it on the old page:

- choose HIV-1 on the Overview (it says 2), then follow "4 confirmed": 0 rows;
- open the confirmed insertions (4 rows), then press the button "HIV-1 2": 0 rows.

**Cause.** The old page kept its filters in three places that did not know of each other:

1. a hidden choice of donor (and "show weaker calls"), remembered from page to page; the menu, the headings and the donor buttons counted with this one;
2. the evidence level in the page address; only the table used it, on top of the first;
3. the Overview's counts by evidence level, which used neither.

The two HIV-1 insertions are *probable*. The button counted "HIV-1", the table showed "HIV-1 **and** confirmed", and nothing on screen said so. The empty
table then looked for weaker calls at the same level only, so it could not say where the two were.

The old Samples page had a second fault of the same kind: it counted an insertion by the level that one sample's own reads would give it (7 for
SRR18286498), while the list it opened went by the level of the insertion (5).

### Hard to read

Eight menu entries, an Overview of about ten blocks, and the reads far down the page of an insertion: below the tier, the facts, the links and the join drawing.
Terms were explained only in pop-ups.

## 2. What keeps the fault from coming back

- **One filter, and it is the page address.** Nothing else decides what a list shows. What the buttons show as chosen is read from the address.
- **One function picks the rows** (`select` in `wallaby/site/js/11-filter.js`). A number and its link are made in one step from one filter: the number is how many rows
  that function returns, and the link opens the same filter.
- **An insertion has one evidence level everywhere.** What one sample's own reads would give is shown as extra information and never counts.
- **No empty dead end.** An empty list says why, and has a button to what does exist: "0 confirmed for HIV-1. Show 2 probable".
- **Two checks that fail if it returns**, see section 6.

Old addresses still work: `#/insertions?tier=1&virus=HIV-1` now opens "0 confirmed for HIV-1" with the button to the 2 probable ones.

## 3. Where things are now

The path is: table of insertions, click a row, reads graph.

| Before | Now |
|---|---|
| Overview: headline, counts, best insertions | **Insertions**, the first page: one sentence, "How to read this page" (folds away), the filters, one table |
| Insertions (list) | the same page. Columns: sample, locus ID, chromosome, start, end, read pairs that cross, gene, donor, evidence |
| Page of an insertion: "The reads", below other blocks | **Reads**, or click any row: the verdict in words, then the reads graph as the largest thing on the page |
| "The join" drawing | replaced by the reads graph |
| Why it has this tier, joins, samples, genes, place on the donor | folded under the graph, same page |
| Overview: seen in more than one sample; the matrix | **Samples**, below the table |
| Samples: quality columns; Sample: quality charts | **Quality**: all samples in one table, and one page for each sample (reads as sequenced, mapped to donor, mapped to human) |
| Overview: by virus | the donor buttons above the table, and **Donors** |
| Donor, Library | **Donors**: click one for its genes, joins, read depth, insertions and bases. "All that were looked for" lists the whole library |
| Screen (donor by sample) | Donors, then "See every donor in every sample" (also under More) |
| Genes, hotspots | More, "Genes hit" |
| Overview: genome map | More, "Along the chromosomes" |
| Run | More, "The run and the machine" |
| Evidence levels, help | More, "Words and evidence levels". Terms underlined with dots explain themselves in place when clicked |
| "Show N other places" (not counted as insertions) | "Not in this table: N more places", under the table |
| Colours (light, dark) | More |
| | new: More, "Check the numbers" |

## 4. What was cut

- Grouping the table by donor, sample or gene: sort the column, or use the pages for these.
- The trail of visited pages, and a colour of its own for each virus. Colours now mean one thing: blue is human, orange is donor, violet is strength of evidence.
- The remembered donor and "show weaker calls" switch (the cause of the fault).

No information was dropped: every field of `results.json` that the old page read is read by the new one.

## 5. The reads graph

Human | Donor | Human, one row for each read pair, each match an arrow in the colour of its genome. A read that changes colour crosses the join. Three more views
of the same reads: on human alone (reads at locus), on the donor alone (reads mapped to donor), and as a table.

It draws only what the results file holds, and says so where something is missing:

- **R1 or R2 is not known**, so rows do not say it.
- **Not every place has its reads in the file.** A run keeps them for 300 places. Until now these were the 300 with the highest score: with 34 samples only 34 of
  the 119 confirmed and probable insertions of the test file would have had a graph. `keep_reads` in `wallaby/results.py` now keeps those of the
  insertions first, in the order of their rank, and of every confirmed or probable one, however many, and of every one that the engine's checks lowered
  from there (`held`: the reader looks at its reads to see why). It changes what is drawn, not what is found or how it is ranked. Places without reads show their counts as a sketch.
- **At most 600 read pairs of one place are in the file.** The graph then says "600 of its 2,785 read pairs are here".

### What a true IGV-style view would need from the pipeline

The bases, mismatches and gaps of each read cannot be shown: the results do not have them. To add, for each match of a read:

| Needed | Where it is lost today |
|---|---|
| which read of the pair (R1 or R2) | `detail()` in `wallaby/loci.py` puts the matches of both reads into one list. Known until there |
| which donor sequence (when a place matches several) | `part()` in `wallaby/loci.py` leaves out `segment.chrom`. Known until there |
| mapping quality | `part()` leaves out `segment.mapq`. Known until there |
| matches on other human chromosomes | `detail()` keeps only those on the chromosome of the place |
| CIGAR (gaps inside a match) | `segment_of()` in `wallaby/segments.py` reads it and keeps only the start, the end and how much is cut off |
| bases and base qualities of the read | `mates_of()` in `wallaby/evidence.py` has the BAM record in hand and does not take them |
| human reference bases around the join (about 150 each side) | not read; needs the recipient FASTA. The donor's bases are already in the results |

The first four cost a few bytes for each match and would give R1/R2 labels at once. The bases of the 9,643 read pairs that the
two real samples keep are about 3 MB, and their qualities as much again, so they are better kept in a small BAM or JSON file for each place beside the page than in it.

Also useful: a line of description for each sample. The dataset files have notes, `results.json` does not carry them.

## 6. How to run the checks

**In the page.** More, "Check the numbers", or `#/check`. "Check now" takes a few seconds, "Check much more" some minutes. In the browser console:
`await wallabyCheck({ most: 20000 })`. It starts from every kind of page and from every donor and sample at every evidence level, then:

- follows every number that counts something, and compares it with the rows of the list it opens;
- compares the rows drawn, the heading, and what the buttons and menus show as chosen;
- counts again from the raw results, with other code than the page's own;
- makes sure that an empty list explains itself and has a way out;
- compares the numbers written into the plain HTML.

**In Python** (in Git Bash put `MSYS_NO_PATHCONV=1` before it):

```
docker run --rm --memory 3g -v "C:/Users/gaming/programming/wallaby:/wallaby" -w /wallaby --entrypoint python dformoso/wallaby-engine:2026.12 -m pytest tests/test_report.py tests/test_results.py -q
```

This compares the numbers in the plain HTML with `results.json` for all 14 made-up runs, for the real two samples and for the 34-sample file, and fails if the
page starts to remember a filter outside the address.

**The 34-sample test file.** `outputs/website_redo/scale/make_scale.py` makes it from the two real samples (same command, with
`outputs/website_redo/scale/make_scale.py` in place of `-m pytest ...`). It is marked as made-up on the page. Then `report outputs/website_redo/scale` builds its page.

**Results on 23 December 2026, with the final code:**

| Data | Pages visited | Numbers read | Followed to their list | Wrong |
|---|---|---|---|---|
| the real two samples (2,041 insertions) | 20,000 | 496,875 | 471,784 | 0 |
| the 34-sample file (10,553 insertions) | 3,000 | 105,587 | 77,878 | 0 |
| 14 made-up runs (none found, failed samples, RNA, one sample, a run in progress, ...) | 3,976 | 58,564 | 45,966 | 0 |

Numbers that were not followed lead to pages beyond the limit set for the check. On the first page of the overnight run each of the 20 counted links and menu entries was also
opened one by one: all land on exactly that many rows. Python: 83 tests passed, 1 skipped (it needs Node, which the engine image does not have; all script files pass Node's syntax check outside it).

Speed: the page of the two samples (2.3 MB) opens in 0.2 s and the page of 34 samples (5.3 MB) in about 1 s, when the machine is not busy with other work. A list of
10,000 insertions takes about 0.1 s.

## 7. What could not be done, and what to know

- **The long run in `outputs/virus_wgs/out` had the old page then** (it has been rebuilt with the new one since). It was started with the copy of the old page files that is in `outputs/website_redo/backup-original`,
  so that this work could not disturb it. It was stopped at 07:36 on 23 December with 7 of 32 samples done (not by this work). Started again without that copy, it
  writes the new page by itself. Started with it, `report outputs/virus_wgs/out` makes the new page afterwards; keep the folder as long as a run uses it.
- That run also began two minutes before `keep_reads` changed (06:50), so its results keep the reads of the 300 places with the highest score. A run started since then has
  the new rule, also for samples that were finished before.
- The 34-sample file is made from two real samples with shifted positions. It tests size and counting, not biology.
- The browser pane was not on screen while this was tested, so pictures were taken by the page itself. Other browsers were not tried.
- `fragment_recall` in `wallaby/score.py` (used with simulated data) counts only fragments in places that keep their reads. For simulated runs with more than 300
  places its number can now come out higher, because insertions keep theirs first.
