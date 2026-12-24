# results.json (version 3)

The one document that the results page and other programs read. `wallaby run` writes it after every
finished sample, so the page can fill in while a run goes on. Everything is plain JSON; positions are
1-based, as in a genome browser. "Donor" is the genome that was transferred (HIV-1, HPV16 ...), "recipient"
the genome it went into (hg38 ...).

Fields marked *(new)* are what version 3 adds to version 2. A reader should treat every field as optional
and show nothing, not an error, when one is missing.

## Top level

| key | meaning |
|---|---|
| `version` | `3` |
| `meta` | headline, sentence, settings, warnings (below) |
| `donor` | `{name, length, circular, contigs, genes}`; `contigs` is `[{name, label, length, circular}]`, one for each virus (or other donor sequence): a run can look for several at once, and `label` is what to call each ("HBV", "HPV16"), `length` of the whole donor is their sum; `genes` is the donor's annotation `[{name, contig, start, end, strand, kind, parts?}]`, `contig` naming the sequence it is on: `kind` is "gene" or "LTR", and a gene whose coding sequence is split (tat, rev; spliced papillomavirus genes) lists its exons in `parts` as `[[start, end], ...]` |
| `recipient` | `{name, chromosomes}`; `chromosomes` is `[[name, length], ...]` for the main chromosomes, in order |
| `samples` | one entry per sample, in the dataset's order |
| `transfers` | the putative insertions, **ranked: most relevant first**; one per place in the genome, all samples together |
| `loci` | the same places as seen in one sample each, with the reads behind them (what `transfers` is made of) |
| `genes` *(new)* | the genes the transfers fall in, with how often |
| `library` *(new)* | the donor library itself, for a page that shows every virus and transposon with its genes and bases: `[{name, label, kind, length, circular, info: {fact: value}, sequence}]`; `info` holds what the manifests know (accession, organism, class, source, whether it is a tool known to work in human cells, how likely the human genome is to hold something like it); `sequence` is the bases, or "" when the whole donor is longer than 8 million bases |
| `screen` *(new)* | every donor sequence against every sample, only when the donor has more than one sequence: `{donors: [{name, label, kind, length, circular}], cells: [{donor, sample, reads, weak, per_million, insertions}], by_donor: [{donor, samples, reads, insertions}]}`; `kind` is "virus", "transposon" or "donor"; `reads` counts the reads that align to the donor with a score of 30 or more (`PRESENCE_SCORE`) and `weak` those that score 20 to 29, which the scan keeps to find short junction overhangs but which a human genome has by the hundred thousand; `cells` lists only the cells that have such reads or an insertion; `by_donor` is ranked (most insertions, then most samples with reads) |
| `cohort` *(new)* | figures for the first page, over the relevant (tier 1 and 2) insertions: `{samples, samples_done, samples_with_insertions, by_tier: {"1": n, ...} (all transfers), by_virus: {contig: {insertions, samples}}, where: {exon, intron, intergenic, ...}, orientation: {"+", "-", "unknown"}, recurrent_sites, recurrent_genes, in_gene}` |
| `hotspots` *(new)* | stretches of a chromosome where transfers of several samples gather |
| `donor_junctions` *(new)* | where on the donor each resolved junction lies, for a donor-wide picture |
| `failures` | `{sample: message}` for samples that failed. A key that is not a sample, such as `recipient index`, is a failure of the run |
| `run` | how the run went: settings, scheduled jobs, machine readings |

## meta

```
title, headline, summary         one line each, ready to show
dataset, library                 library is "dna" or "rna" (an RNA join marks a transcript, not the DNA insertion)
note                             extra caution for the reader, may be ""
warnings: [str]                  things the reader must know, e.g. genes could not be named
annotated: bool                  false when no gene file was given: then "no gene" must not be claimed
calling: {...}                   the thresholds the run used, including `alpha`, the expected number of places in the genome that chance
                                 may give (0.05)
tiers *(new)*: [{tier, label, rule}]   the legend of the four tiers, ready to show (see below)
generated, finished, machine, versions
fixture: true                    only in made-up test documents: the page shows a "not real results" banner
```

## Tiers and rank *(new)*

Every transfer has a `tier` from 1 to 4 that says how sure the evidence makes us, and a `rank` (1 = show first).
The engine decides both so that the page, the CSV and the command line agree. The tiers use the evidence of all
samples together:

| tier | label | rule |
|---|---|---|
| 1 | Confirmed | the two genomes meet at one exact base (split reads) in 5 or more separate fragments **and** a read pair spans the join; or 3 or more fragments and both ends of the insertion were found |
| 2 | Probable | the join is resolved to the base in 3 or more fragments, or 5 or more read pairs span it |
| 3 | Possible | 2 fragments resolve the join, or a join or a cut plus a spanning pair, or 2 spanning pairs |
| 4 | Weak | one uniquely placed read or pair is all there is |

A cut (reads that stop matching the recipient, with no read running on into the donor) never reaches tier 1 or 2 by itself: a stretch
of the recipient that resembles the donor makes cuts of many fragments with hardly a spanning pair, while a real junction gives spanning
pairs and split reads in comparable numbers.
`rank` orders by tier, then by the number of samples the place is seen in, then by the fragments at the best
join, then spanning pairs, then score. The page lets the reader re-sort but opens in this order.

## samples[i]

```
name, stage ("waiting"|"reading"|"scanning"|"aligning"|"evidence"|"done"|"failed"), since, message
accession *(new)*                the run accession if the sample was downloaded, else ""
input_gb *(new)*                 size of the reads as downloaded, if known
sequenced, trimmed               read pairs before and after trimming (sequenced may be an estimate from a sample of the reads)
donor_pairs                      pairs with a mate on the donor
viral_fraction *(new)*           donor_pairs / sequenced, to 4 significant digits (HIV in a WGS sample is about 1e-6 or less)
donor_depth *(new)*              {bin, mean: [..], contigs: [{name, length, reads, strong, mean: [..]}]}: mean depth of the donor-aligned reads, one number per
                                 `bin` bases; `contigs` has one entry for each donor sequence, with the number of reads on it (`reads`, from a score
                                 of 20) and those that score 30 or more (`strong`, what says the donor is in the sample), and `mean` is all of
                                 them one after the other
crossing, split                  reads that cross between the genomes, and those that split
loci                             how many loci this sample has
alone *(new)*                    fragments that crossed between the genomes but landed alone: the sample's noise. The more there are, the
                                 more fragments a place needs before chance can be ruled out (see Chance)
insertions *(new)*               ids of the transfers this sample takes part in, in rank order
tiers *(new)*                    {"1": n, "2": n, "3": n, "4": n}: its transfers by the tier that THIS sample's own evidence would give
                                 (the tier of the transfer, which pools all samples, is in `transfers`)
quality, insert_peak, duplication, gc, q30, adapter_trimmed     read quality figures from the trimmer
profile                          per step: seconds, CPU seconds, memory
```

## transfers[i]

```
id, rank, tier, tier_label       (new: rank, tier, tier_label)
chr, start, stop                 the stretch that the loci of all samples cover
samples: [name], n_samples        (new: n_samples)
loci: [key]                      keys into `loci`
reads, fragments *(new)*, split, discordant, score
confidence                       "high" | "medium" | "low" (the best of its loci; the tier is the better guide)
donor: [lo, hi]                  the span of the reads on the donor (2nd to 98th percentile of their positions). It does not
                                 wrap around the end of the donor: where the junction reads lie near both ends (HIV-1 AF033819.3,
                                 whose host junctions are at 8,632 and 180) it is wide. Use `donor_junctions` for the exact places.
breakpoint                       the best join, or null: {recipient, flank ("L"|"R"), orientation ("+"|"-"|null),
                                 donor_chrom, donor, reads, split, clipped, fragments, microhomology, reach, genes?, where?}
                                 `reach` is [bases of the longest recipient match, bases of the longest donor match] among the join's split reads, or null
                                 (a cut): a junction whose reach is under 35 on either side, with three or more fragments and under three pairs across it,
                                 is capped at tier 3 and flagged `short_overhang`
                                 `donor` is null when only cut reads show the place (the donor base is unknown)
joins: [≤4 of the same]          every join found, strongest first
resolved *(new)*: bool           the breakpoint has both a recipient and a donor base, read through by split reads
both_flanks *(new)*: bool        a join was found on each side of the insertion
orientation *(new)*              the breakpoint's orientation, or null
virus *(new)*, viruses *(new)*   the donor sequence the fragments of this place mostly match (a `donor.contigs[].name`), and {contig: fragments} for
                                 all of them; where `donor` holds one virus these are just its name
genes, where, breakpoint_genes   gene names (", " separated; "" if none), "exon" | "intron" | "intergenic" | ...
why *(new)*: [str]               short reasons, strongest first, ready to show:
                                 "25 split reads from 9 fragments meet at chr1:150,578,493 and hpv16:7,269"
flags *(new)*: [{code, text}]    cautions, ready to show. Codes: unresolved, single_fragment, one_sided,
                                 duplicates, low_uniqueness, shared_junction, could_be_chance, short_overhang
significant *(new)*: bool        chance does not explain the fragments (see Chance); a transfer that is not significant has tier 4
log10_e *(new)*                  log10 of the expected number of places in the genome where unrelated fragments would pile up like this
                                 (-40 is one in 10^40); below log10(alpha) means significant
chance *(new)*                   the same in words: "about 1 in 10^40", "no better than chance"
by_sample *(new)*: [{sample, locus, reads, fragments, split, discordant, score, confidence, tier, log10_e,
                     breakpoint: {recipient, donor} | null}]     one row per sample, best first: this feeds matrices;
                                                                  `tier` is that of this sample's evidence alone
gene_models *(new)*: [{name, start, end, strand, exons: [[start, end], ...]}]
                                 the genes at the stretch, or when it lies between genes the nearest one on each side (within
                                 100 kb), at most 3: for drawing a gene strip with the insertion on it. Empty without annotation.
```

## loci[i]

One place in one sample (this is what version 2 already had).

```
key ("sample:id"), id, sample, chr, start, stop, reads, pairs, fragments, types, kinds, split, discordant, shared,
unique, score, confidence, significant *(new)*, log10_e *(new)*, viruses *(new)* ({contig: fragments}), donor [lo, hi], genes, where, nearest, distance,
breakpoints [...same shape as a join],
detail: [[kind, name, recipient parts, donor parts, flags], ...]
    kind: 0 = 1Md_1Mr, 1 = 1Md_2Mr, 2 = 2Md_1Mr, 3 = other
    a part is [start, end, soft/hard clipped bases before, after, strand]
    flags: 1 = a split read, 2 = uniquely placed
```

`detail` is what the page draws the reads of an insertion from (Human | Donor | Human), so not every locus can keep it: 300 do, and the others have `[]`.
The loci of the insertions come first, in the order of their rank, and those of confirmed and probable insertions keep theirs even beyond the 300; loci that make no
insertion follow, by score (`keep_reads` in `wallaby/results.py`). Documents written before that kept the 300 loci with the highest score.

What `detail` does not say, and a page therefore cannot show: which of the two reads (R1 or R2) a part belongs to, which donor sequence a donor part lies on when the
fragments of a locus match several, parts on other chromosomes than the locus's own, how sure the aligner is of each part, and the bases, qualities and CIGAR of the reads.

## Chance and what to show by default *(new)*

Whether fragments could have landed together by chance is worked out for every locus (from its sample) and every transfer
(from all its samples), by the model in `wallaby/significance.py`. A sample's noise is the number of crossing fragments that landed alone
(`samples[].alone`); chance would pile `k` of them in one chain with an expected count `E(k)` places in the genome, and a place is
`significant` when E is below `meta.calling.alpha`. The fragments needed grow only with the logarithm of the noise: up to about 300 lone
fragments 2 are enough, up to 10,000 it takes 3, at 100,000 it takes 5. Chance is not the only way to be wrong: a stretch of the recipient
that resembles the donor piles fragments up just as an insertion does and is "significant". The tiers and cautions deal with that.

What a page shows by default is the relevant part: transfers of tier 1 and 2 (confirmed or probable), which are all significant. The rest
(tier 3 "possible", tier 4 "weak", anything not significant, and loci that make no transfer) is kept in the document and shown when the reader asks:
one button for each level, with the number of rows that it leads to. If no transfer is of tier 1 or 2, tier 3 is shown by default and the page says why.
Lists derived from transfers (samples, donors, genes, hotspots, the matrix) follow the same choice.

An insertion has one level wherever the page counts it: the `tier` of the transfer, which pools all its samples (4 when it is not `significant`). What one sample's
own reads would give (`by_sample[].tier`, `samples[].tiers`) is shown beside it and never decides which rows a list holds. What a list is narrowed to stands in the page's
address and nowhere else, and one function (`select` in `wallaby/site/js/11-filter.js`) picks the rows; a number that leads to a list is the length of what it returns.

## The packed form *(new)*

A run of 40 samples has some 17,000 insertions and 36,000 places, and written out as above that is 85 MB (2.7 MB a sample): a browser cannot read a 500 MB text, so
the page would stop at about 190 samples, and it is heavy long before. So the page does not read `results.json`. `wallaby/pack.py` makes the same findings into a packed
form, a fifth of the size, which the page carries (`write_page`) and which a run writes beside `results.json` as **`results.page.json`** (the page of a run in progress reads it
instead of the whole file, and reads `results.json` when a run has not written it). `results.json` itself is as it was, for every other reader. A page reads any of the forms:
a document with no `pack` key is read as the document above, so a page of an older run still draws, and `pack` leaves a document that it cannot read (a place that two
insertions name wrongly, a field of a kind it does not know) as it is. `wallaby.pack.unpack` makes the document again.

What the packed document has: every key of the document except the ones below, and `pack`:

```
pack: {v: 1, texts, transfers, loci, details, place_joins, joins, by_sample, flags, why, models, hotspots, donor_junctions, genes, insertions}
```

- **tables** (`transfers`, `loci`, `place_joins`, `joins`, `models`, `hotspots`; `donor_junctions` and `genes` when they are not rebuilt): `{n, k, c, s, m}`: the number of rows, the
  kind of each column, the column (one value for each row; `m`: the rows that do not have the field) or, for a field that most rows lack, `s`: `{at: [rows], v: [values]}`.
  Kinds: `r` the value; `b` true or false as 1 or 0; `s` a text, as its number in `texts` (-1 for none); `ls` a list of texts; `ds` a dictionary of texts to values, flat; `se` the
  two numbers of `shared_end`; `span` the distance from the column `start` (every `stop`, and the `end` of a gene model); `near` the distance from the start of the place that the row belongs to (the base of a join).
- **`transfers`** holds an insertion as a row, and beside the columns `follows` and `rel`. A field that is only the sum or the union of what its places say (`rank` is its
  place in the list; `start`, `stop`, `chr`, `samples`, `n_samples`, `reads`, `split`, `discordant`, `fragments`, `score`, `confidence`, `donor`, `genes`, `where`;
  `tier_label` from `tier`; `shared_end` and `breakpoint_genes` from its cautions and its join) is left out where it is so: `follows[field] = {x: [[row, value]], a: [rows without it]}`
  says where it is not. `rel` has what is a list for each insertion: `lo` its places (their numbers in `loci`), `jn` its joins (-1: the first four of its only place; n: n rows of `joins`
  follow; -3: it has no `joins` key), `bk` the best join (-1: `breakpoint` is null; -3: it has no `breakpoint` key; n: the n-th of its joins, or, when n is as many as there are joins, the one that follows
  them in `joins`), `nb` how many samples' shares it has (rows of `by_sample`; null: it has no `by_sample`), `fl` its cautions, `wy` its reasons, `gm` its gene models.
- **`loci`** is the table of places, with `nb` (how many joins each has, -1 for no `breakpoints` key, rows of `place_joins` one after another), `keyed` (the key is `sample:id`; when it is not, `keys` lists them), `no_detail` (the places that have no `detail` key at all, as opposed to an empty one), and the reads of
  the places that keep them in `details`: `[[place, rows]]`, each row as `detail` above except that a read named `SAMPLE.number` has the number alone and the matches on the recipient
  are counted from the start of the place. `place_joins.follows` says the same of `genes` and `where` of a join (they are the place's).
- **`by_sample`**: for each row of an insertion's samples, `l` its place (its position among the insertion's), `t` the level that this sample's own evidence gives, `k` which join of the place is
  its best (-1 none, -2: `x` has the whole row); the reads, fragments, split, discordant, score, confidence and chance of a sample's row are those of its place. `n` is the number of rows,
  the length of `l`, `t` and `k`; `x` is `[[row, the whole row]]`.
- **`flags`**, **`why`**: the words of a caution (with its code) or of a reason, each once, with a mark where a number stood (`\u0001` a plain number, `\u0002` one with commas, a leading
  `\u0003` for a text that is kept as it is, which is also how a text with a whole number of 2^53 or more is written: the page reads numbers as doubles, which hold no more than that exactly);
  a caution or a reason is `[words, number, ...]`. A caution that has a field besides `code` and `text` is not packed (the document is left as it is, so that nothing is lost). **`models`**: each gene round an insertion once, `ex` its exons as steps (start, length, gap, length, ...).
- `samples` have no `insertions` (they are the insertions that name them, in the order of `transfers`; `pack.insertions` lists the samples that had the field) and, where `donor_depth.mean`
  is all the donors' `mean` one after the other (it always is), `mean_of_contigs: true` instead of `mean`. `genes` and `donor_junctions` are not stored when the page can make them from the
  insertions exactly as the engine did (`pack.genes: true`, `pack.donor_junctions: true`); the page makes `donor_junctions` when it is asked for.

`pack.v` is the form (now 1): a page, and `wallaby.pack.unpack`, refuse another one rather than guess. `results.page.json` is written when a document can be packed; when a later write cannot pack its
document, the file of the earlier one is removed, so that the page of a run in progress reads `results.json` and never an older `results.page.json`. A page that is kept as it was for a run
(`WALLABY_SITE`) and cannot read the packed form (it has no `function inflate`) is given the whole document, as before: `pack.py` and `site/js/05-pack.js` belong together.

What is not as in the document: the exons of a gene are the stretches they cover (those of transcripts that overlap are one; the gene strip draws no more), and a whole number that was
written with a decimal point (6.0) is written without it. Everything else comes back as it was (`tests/test_pack.py`; `node tools/check-pack.mjs results.json` checks that the page's
reader, `wallaby/site/js/05-pack.js`, makes every row of a document as the document has it). On the 42 samples of 2026-12-24: `results.json` 85.4 MB, `results.page.json` 16.7 MB, page 13.8 MB to 5.2 MB.

## genes *(new)*

```
[{gene, n_transfers, n_samples, samples: [name], transfers: [id], best_tier,
  positions: [{chr, pos, transfer}], where: {"exon": n, "intron": n, ...}}]
```
Strongest first: by best tier, then n_samples.

## hotspots *(new)*

Transfers on one chromosome with no more than 50 kb between neighbours, in which two or more samples take part.

```
[{id, chr, start, stop, n_transfers, n_samples, samples: [name], transfers: [id], genes: "A, B"}]
```
Strongest first: by n_samples, then n_transfers.

## donor_junctions *(new)*

```
[{transfer, contig, pos, flank, orientation, fragments, tier}]     contig is the donor sequence, pos the base on it, 1..its length
```

## run

```
threads, memory_gb, aligner
jobs: [{job, sample, threads, start, end, gb?}]    job is "download" | "unpack" | "scan" | "recipient" | "evidence" | "index <genome>";
                                                  start and end are seconds since the run began; gb = size, for downloads
                                                  and unpacking. A download uses no threads (threads is 0): it waits on the line.
telemetry: [{t, cpu, cores[], memory_gb, read_mb_s, write_mb_s, host_cpu?, host_memory_gb?, gpu?, gpu_memory_gb?, gpu_watts?}]
usage: {seconds, cpu_mean, cpu_p95, memory_peak_gb, ...}
```

## status.json

While a run goes on the engine also writes `status.json` beside the results, once a second:
`{time, dataset, threads, busy, started, samples: {name: {stage, since, note?, ...}}, telemetry: [...last 120 readings]}`.
`note` says what a waiting or reading sample waits for ("waiting for disk", "12.3 GB"); `reused` is true for a sample that an earlier run had finished.

## Several viruses at once *(new)*

A dataset's donor can be one FASTA file with many sequences: HPV16, HPV18, HBV, HTLV-1, EBV, MCPyV and so on, or a library of transposons.
Every read is looked for against all of them in the same pass, so it costs no more than one. Each sequence is circular or not on its own (a
papillomavirus is, HIV-1 is not): a dataset says so with `donor_circular = ["NC_001526.4"]`, or the donor's GFF with `Is_circular=true`
does. The page then shows, wherever a donor appears: which virus an insertion involves (`virus`, labelled with `donor.contigs[].label`), a
filter by donor with the number of rows for each, and a page for each donor (gene track from `donor.genes` by
`contig`, junctions from `donor_junctions` by `contig`, depth from `samples[].donor_depth.contigs`, bases from `library`). With a single sequence none of this shows.
Transposons are donors like viruses: an element that is found joined to human sequence is an insertion of it.

## Screening many donors against many samples *(new)*

A dataset can name a manifest of its donor's sequences (`donor_manifest = "data/ref_genomes/screen/donors.json"`, written by
`tools/make_donor_library.py`) that gives each sequence a label, a kind (virus, transposon) and whether it is circular. Every sample is then
looked at for all of them at once, and `screen` has the result as a matrix: for each donor and each sample, how many reads matched
(`reads`, and `per_million` of the sample's pairs) and how many insertions of it were found (`insertions`, tiers 1 and 2). Reading it:
a donor with reads but no insertion is present in the sample's DNA without being joined to the human genome (episomal virus, contamination, a
vector); a donor with insertions is joined. A big library makes `donor_depth.contigs` sparse: only the donors with reads are listed, and only
the 25 busiest carry their depth (`mean`); the others have `mean: []`.
