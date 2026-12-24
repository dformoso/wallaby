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
| 1 | Confirmed | the two genomes meet at one exact base (split reads) in 5 or more separate fragments **and** a read pair spans the join; or 3 or more fragments and both ends of the insertion were found; at each join some read runs 35 or more bases into each genome, and no sample that shows the place has more than twice as many fragments of the donor here as it has reads that match the donor |
| 2 | Probable | the join is resolved to the base in 3 or more fragments, with some read running 35 or more bases into each genome; or 5 or more read pairs span it, each with a human mate of 30 or more bases at that place; and no sample that shows the place has more than twice as many fragments of the donor here as it has reads that match the donor |
| 3 | Possible | 2 fragments resolve the join, or a join or a cut plus a spanning pair, or 2 spanning pairs; also any place that would be better but fails a check of the two tiers above (its cautions say which) |
| 4 | Weak | one uniquely placed read or pair is all there is |

A cut (reads that stop matching the recipient, with no read running on into the donor) never reaches tier 1 or 2 by itself: a stretch
of the recipient that resembles the donor makes cuts of many fragments with hardly a spanning pair, while a real junction gives spanning
pairs and split reads in comparable numbers.
`rank` orders by tier, then by the calls that the checks below did not lower, then by the number of samples the place is seen in, then by the fragments at the best
join, then spanning pairs, then score. The page lets the reader re-sort but opens in this order.

### The checks of the first two tiers *(new)*

Counting fragments and pairs is not enough, because a repeat gives as many of them as an insertion does. So what is counted has to prove itself. Three checks, each
made from fields that every saved scan already has (nothing is read again), lower a call that fails one to tier 3 (a Confirmed call goes to tier 2 instead when what still counts is enough for
Probable) and say why in `why` and `flags`:

- **The join must be read through on its own.** Some split read must run 35 or more bases into each genome (`breakpoint.reach`; `MIN_REACH`), and of the shorter side 30 or more bases
  must be ones that only that genome explains: the bases that both genomes share at the join (`microhomology`) say nothing of either. No number of pairs makes up for it, and a join with
  one split fragment is judged like any other. A real junction falls anywhere along its reads, so a fragment of it stops short of 35 bases on a given side about 1 time in 7 with 150-base
  reads if it falls at a uniform place, and 1 time in 4 on the human side in the stored reads of the real calls of the 32-genome run (1 in 6 on the donor side); the chance that k fragments
  all stop short is that to the power k, which falls fast (a real junction of 3 fragments is missed about 2 times in 100, one of 5 fragments about 1 in 1,000). Chance and repeats do not grow with k:
  of the 5,112 joins that the chance model calls chance, 0.2% have any read past 35. A breakpoint without a stored `reach` (an older scan) counts as it always did.
  `both_flanks` is true when a join that passes this check was found on each side. Flag `short_overhang`.
- **A pair counts only where its mate is.** A pair with one mate on each genome counts for the first two tiers only if its stored reads (`detail`) show a human mate of 30 or more
  bases in the place (what the engine asks of any mate, `Rules.min_mapped`) and a donor mate of 30 or more, and copies of one molecule (the same starts on every match) count once.
  A read of a donor that is in the sample in hundreds of thousands of copies carries, about one time in five, a stretch of 21 bases that is found in the genome by chance (one
  read in 1.5 million for 30 bases), and the pair is then counted in a place only 20 to 28 bases wide while its human mate lies elsewhere; a place narrower than 30 bases holds no
  mate at all. `counted_pairs` says how many of the `discordant` pairs count, when that is fewer. Only the stored reads can be looked at (at most 600 for a place, split reads first),
  so it is a lower bound where a place filled them; a place whose reads were not kept counts as the engine counted it. Flag `short_mates`.
- **The donor must be in every sample that shows the place.** Every fragment of an insertion is a read of the donor, and all but the few whose donor part is shorter than 30 bases
  match it over 30 bases or more (`samples[].donor_depth.contigs[].strong` counts those). A sample with at least 3 fragments of the call's donor sequence at the place and more than twice as many of them as it has reads that
  match that sequence well cannot hold that insertion: what the place shows there comes from the human genome and a short stretch of the donor that it resembles. (Simulated insertions
  of 30 or more bases give 1.1 to 1.3 fragments for each such read, and the sure calls of a real run 0.27 at most.) The call is then at most Possible, and so is the row of that sample
  in `by_sample`. A sample or a sequence that `donor_depth` does not list is not held against it. Flag `donor_absent`. Because it needs a sample that lacks the donor, this check can
  lower a call when such a sample finishes.

A call that the rule before 2026-12-25 made Confirmed or Probable and that a check lowered to Possible has `held`, the tier it had; the reads behind it are kept for the page, and it comes after the
other calls of its tier. These numbers are for reads of 100 bases or more cut at random places: shorter reads cannot reach 35 bases on both sides, and a protocol that cuts every
molecule at the same place changes what a fragment is.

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
                                 (a cut): a join that no read runs 35 or more bases into on either side, and 30 or more of them that only that genome explains (`microhomology` is
                                 taken off), is not counted as read through: it is capped at tier 3 and flagged `short_overhang`, whatever the number of pairs
                                 `donor` is null when only cut reads show the place (the donor base is unknown)
joins: [≤4 of the same]          every join found, strongest first
resolved *(new)*: bool           the breakpoint has both a recipient and a donor base, read through by split reads
both_flanks *(new)*: bool        a join that is read through and passes the check on `reach` (see the checks) was found on each side of the insertion
orientation *(new)*              the breakpoint's orientation, or null
virus *(new)*, viruses *(new)*   the donor sequence the fragments of this place mostly match (a `donor.contigs[].name`), and {contig: fragments} for
                                 all of them; where `donor` holds one virus these are just its name
genes, where, breakpoint_genes   gene names (", " separated; "" if none), "exon" | "intron" | "intergenic" | ...
why *(new)*: [str]               short reasons, strongest first, ready to show:
                                 "25 split reads from 9 fragments meet at chr1:150,578,493 and hpv16:7,269"
flags *(new)*: [{code, text}]    cautions, ready to show. Codes: unresolved, single_fragment, one_sided,
                                 duplicates, low_uniqueness, shared_junction, shared_donor_end, could_be_chance, short_overhang,
                                 short_mates (the pairs that can be shown to count are too few), donor_absent (a sample has too few reads of the donor)
counted_pairs *(new, optional)*  how many of the `discordant` pairs can be shown to count (see the checks); only where that is fewer than all of them
held *(new, optional)*           1 or 2: the tier that the rule before 2026-12-25 gave (Confirmed or Probable), on a transfer that a check lowered to Possible; its reads are kept
significant *(new)*: bool        chance does not explain the fragments (see Chance); a transfer that is not significant has tier 4
log10_e *(new)*                  log10 of the expected number of places in the genome where unrelated fragments would pile up like this
                                 (-40 is one in 10^40); below log10(alpha) means significant
chance *(new)*                   the same in words: "about 1 in 10^40", "no better than chance"
by_sample *(new)*: [{sample, locus, reads, fragments, split, discordant, score, confidence, tier, log10_e,
                     breakpoint: {recipient, donor} | null}]     one row per sample, best first: this feeds matrices;
                                                                  `tier` is that of this sample's evidence alone (at most 3 where it has too few reads of the donor)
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
The loci of the insertions come first, in the order of their rank, and those of confirmed and probable insertions, and of those that the checks lowered from there (`held`),
keep theirs even beyond the 300; loci that make no insertion follow, by score (`keep_reads` in `wallaby/results.py`). Documents written before that kept the 300 loci with the highest score.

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
