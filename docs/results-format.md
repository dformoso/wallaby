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
| 1 | Confirmed | the genomes meet at one exact base (split reads) in 5 or more separate fragments and a read pair with a human mate of 30 or more bases at that place and a donor mate of 30 or more spans the join; or in 3 or more fragments and both ends of the insertion were found; a join counts only if some read runs 35 or more bases into each genome, 30 or more of them bases that only that genome explains (not the bases that both genomes share at the join); and no sample that shows the place has more than twice as many fragments of the donor here as it has reads that match the donor (a sample with fewer than 3 such fragments is not judged) |
| 2 | Probable | the join is resolved to the base in 3 or more fragments, with some read running 35 or more bases into each genome, 30 or more of them bases that only that genome explains (not the bases that both genomes share at the join); or 5 or more read pairs span it, each with a human mate of 30 or more bases at that place and a donor mate of 30 or more (copies of one molecule count once); and no sample that shows the place has more than twice as many fragments of the donor here as it has reads that match the donor (a sample with fewer than 3 such fragments is not judged) |
| 3 | Possible | 2 fragments resolve the join, or a join or a cut plus a spanning pair, or 2 spanning pairs; also any place that would be better but fails a check of the two tiers above (its cautions say which) |
| 4 | Weak | one uniquely placed read or pair is all there is, or too few fragments to rule out chance in a sample with this much noise |

(The rule texts are `meta.tiers`, from `legend()` in `wallaby/rank.py`; a test holds this table to them.)

A cut (reads that stop matching the recipient, with no read running on into the donor) never reaches tier 1 or 2 by itself: a stretch
of the recipient that resembles the donor makes cuts of many fragments with hardly a spanning pair, while a real junction gives spanning
pairs and split reads in comparable numbers.
`rank` orders by tier, then (within the possible calls) the calls that a check lowered to Possible (`held`) after the others (a call lowered from Confirmed to Probable is not held and stays among the other Probable ones), then by the number of samples the place is seen in, then by the fragments at the best
join, then spanning pairs, then score. The command line and the CSV files use this order. The results page opens in an order of its own (the insertions whose reads are kept, a join read through, the fewest failed checks of the numbers it shows and of the engine's cautions, a held call after one that is not held, then the engine's level and the fragments; `order=engine` in its address gives this order: `docs/handover/08-website.md`).

### The checks of the first two tiers *(new)*

Counting fragments and pairs is not enough, because a repeat gives as many of them as an insertion does. So what is counted has to prove itself. Three checks, each
made from fields that every saved scan already has (nothing is read again), lower a call that fails one to tier 3 (a Confirmed call goes to tier 2 instead when what still counts is enough for
Probable) and say why in `why` and `flags`:

- **The join must be read through on its own.** Some split read must run 35 or more bases into each genome (`breakpoint.reach`; `MIN_REACH`), and of the shorter side 30 or more bases
  must be ones that only that genome explains: the bases that both genomes share at the join (`microhomology`) say nothing of either. No number of split reads makes up for it, and a join with
  one split fragment is judged like any other. A join that fails this check cannot make a call Confirmed, and Probable only through 5 or more pairs that count (the next check): with fewer
  pairs the call is Possible. A real junction falls anywhere along its reads, so a fragment of it stops short of 35 bases on a given side about 1 time in 7 with 150-base
  reads if it falls at a uniform place, and 1 time in 4 on the human side in the stored reads of the real calls of the 32-genome run (1 in 6 on the donor side); the chance that k fragments
  all stop short is that to the power k, which falls fast (a real junction of 3 fragments is missed about 2 times in 100, one of 5 fragments about 1 in 1,000). Chance and repeats do not grow with k:
  of the 5,112 joins that the chance model calls chance, 0.2% have any read past 35. A breakpoint without a stored `reach` (an older scan), or with one that is not made of
  numbers, counts as it always did. `both_flanks` is true when a join that passes this check was found on each side. Flag `short_overhang`.
- **A pair counts only where its mate is.** A pair with one mate on each genome counts for the first two tiers only if its stored reads (`detail`) show a human mate of 30 or more
  bases in the place (or within 50 bases of it; 30 is what the engine asks of any mate, `Rules.min_mapped`) and a donor mate of 30 or more, and copies of one molecule count once. Copies
  are told by a key like the engine's `fragment` (where the molecule began on each match), rebuilt from the stored parts: it is not the same key, because it has no chromosome, it includes
  matches that are not primary and it sees only the recipient matches on the locus's chromosome, so copies that differ in a secondary match could count as two molecules.
  A read of a donor that is in the sample in hundreds of thousands of copies carries, about one time in five, a stretch of 21 bases that is found in the genome by chance (one
  read in 1.5 million for 30 bases), and the pair is then counted in a place only 20 to 28 bases wide while its human mate lies elsewhere; a place narrower than 30 bases holds no
  mate at all. `counted_pairs` says how many of the `discordant` pairs count, when that is fewer (it is never more than the engine counted). A place whose reads were not kept, or whose
  stored rows are not laid out as `loci.detail` writes them (`read_row` and `read_part` in `wallaby/loci.py` read them; a row of another size, or without numbers where the bases are, is
  not guessed at), counts as the engine counted it. A stored row that also carries a junction (flag 1) counts like any other pair row: the engine left such a pair out of
  `discordant` where its junction lies in the place, which a stored row cannot show, but leaving these rows out would leave a deep place, whose rows are mostly junction rows, with no
  pairs to show at all, and the count stays under the engine's own. Flag `short_mates`.

  **The 600 stored rows make `counted_pairs` a lower bound.** A scan keeps at most 600 rows for a place (`Calling.shown_pairs`), the rows that show a junction first, so a deep place can fill
  them with split reads and keep few pair rows, or none. In the 32-genome run (ids of the results of 2026-12-24) 12 places that have pairs hold 600 rows and no plain pair row (all KSHV, in
  #1715, #6770, #10994, #6187, #10129, #10647, #9431 and #3705; the two-genome overnight screen has 4 more, all tier 3), and the two deepest real calls, #10408 (79 of its 424 pairs count) and
  #10402 (180 of 359), are Confirmed only through the pairs that were kept (5 or more fragments at the join and one pair that counts; neither has both ends). A deeper sample whose 600 rows
  hold no pair row of the kind that counts (one mate on each genome) would count no pair: a call with a proven join would then stay Probable (Confirmed needs both ends proven) and a call
  that rests on pairs alone would be Possible, however many pairs the engine counted. So when a real deep call is reported as lowered, look at `counted_pairs` first. The exact number of
  pairs with a human mate of 30 bases or more in the place should be stored for every place at the next bump of `EVIDENCE` (a bump makes every saved scan invalid, and a re-scan takes
  days, so it was not done with this change); until then the number is a lower bound.
- **The donor must be in every sample that shows the place.** Every fragment of an insertion is a read of the donor, and all but the few whose donor part is shorter than 30 bases
  match it over 30 bases or more (`samples[].donor_depth.contigs[].strong` counts those). A sample with at least 3 fragments of the call's donor sequence at the place and more than twice as many of them as it has reads that
  match that sequence well cannot hold that insertion: what the place shows there comes from the human genome and a short stretch of the donor that it resembles. (Simulated insertions
  of 30 or more bases give 1.1 to 1.3 fragments for each such read, and the sure calls of a real run 0.27 at most.) The call is then at most Possible, and so is the row of that sample
  in `by_sample`. A sample or a sequence that `donor_depth` does not list is not held against it. Flag `donor_absent`. Because it needs a sample that lacks the donor, this check can
  lower a call when such a sample finishes.

  **Which sequence is judged.** The check judges one sequence, the call's donor `virus` (the one that most fragments of the place match, over all samples), in every sample. The sentences of `why`
  that are about the join name the join's own sequence (`breakpoint.donor_chrom`), which can differ from `virus` (58 of the 16,691 places of the 32-genome run, 10 of the 2,041 of the overnight
  screen; 6 of them among the calls that were Confirmed, Probable or lowered); the sentence about a sample that lacks the donor names `virus`. So a sample whose own fragments at the place
  are mostly of another sequence is not judged against that one, and where a place has fragments of several sequences (#16023 has hhv6b, kshv, hhv6a and others; 8 of its 9 samples pass
  because they hold fewer than 3 fragments of hhv6b) the other sequences go unchecked. Two other choices were measured on both runs with the real ranking: judging the join's own sequence
  would lower one more call of the 32-genome run (#11783, to Possible, although its pairs are of the HIV-1 vector, which its sample has in 84,010 reads, so the reason would be a coincidence);
  judging each sample by the sequence that dominates its own fragments would lower one more (#5745: a sample with no adenovirus read has 5 adenovirus fragments there; of the 32,734 pairs
  of a sample and a place in that run, the sequence that dominates the sample's fragments is not the call's in 88, and 11 of those would newly fail); judging every sequence in every sample
  would lower both. None changes a known real call, promotes anything or changes the overnight screen. They were not adopted, to keep the answer, and because each widens what one stray
  sample can veto (a few fragments of a donor that it lacks), which grows with the number of samples and sequences; the 300-sample run is the time to measure again.
- **Artifact gate for Confirmed and Probable.** So that tiers 1 and 2 hold only genuine nuclear-genome integration candidates, a call is also capped at tier 3 (`Possible`, with `held` set when the earlier rule made it Confirmed or Probable, keeping its reads for review) if it matches a lab vector or plasmid decoy (`lab_vector`, including split-vote attribution when homologous plasmids collectively outvote a shared cassette such as `Tn3`/`bla`, when a resolved breakpoint with ≥2 split fragments lies on a vector contig, or on an internal non-TIR break inside a plasmid-backbone element such as `Tn3`/`Tn5`/`Tn7`/`Tn10`), matches a non-human eukaryotic negative control (`negative_control`), lies on the mitochondrial genome (`mitochondrial`, `chrM`/`MT`), lies on an unplaced/alternate/decoy contig (`unplaced_contig`, `chrUn*`/`*_random`/`*_alt`/`*_fix`/`*_decoy`/`chrEBV`/`hs37d5`/`HLA-*`), spans only a short host segment enclosed by donor matches with no flanking discordant pairs (`masked_patch`), has fewer than half uniquely placed fragments (`low_uniqueness`, even when resolved), or is a `shared_te` inside a known human RepeatMasker TE (`known_human_te_site`). Each sample's own tier in `by_sample` is similarly capped at 3.

A call that the rule before 2026-12-25 made Confirmed or Probable and that a check lowered to Possible has `held`, the tier it had; the reads behind it are kept for the page (like those of a Confirmed
or Probable call, beyond the 300 that other loci share), and it comes after the other calls of its tier. Its `why` has no chance sentence ("unrelated fragments would pile up like this ..."), whichever
check lowered it: the chance model assumes that unrelated fragments land at random, and a lowered call is one whose reads pile up for another reason (a repeat, bases that both genomes share, a
stretch that matches by chance in the reads of an abundant donor, a donor that the sample lacks), so that figure would only seem to contradict why it was lowered; `log10_e` and `chance` are still given.
These numbers are for reads of 100 bases or more cut at random places: shorter reads cannot reach 35 bases on both sides, and a protocol that cuts every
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
                                 (a cut). A join counts as read through only if both numbers are 35 or more and the smaller one has 30 or more bases that only
                                 that genome explains (`microhomology` is taken off): one side that is short is enough to fail it. A join that fails is flagged
                                 `short_overhang` and cannot make the call Confirmed or Probable by itself (it is Possible), however many split reads there are;
                                 5 or more pairs that count can still make the call Probable (see the checks)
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
                                 short_mates (the pairs that can be shown to count are too few), donor_absent (a sample has too few reads of the donor),
                                 mitochondrial, unplaced_contig, masked_patch, clipped_mates, lab_vector, negative_control, known_human_te_site, strand_bias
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
    (donor parts append the donor contig name as a 6th element when a locus touches more than one donor contig)
    flags: 1 = a split read, 2 = uniquely placed (they add up)
```

The layout is written once, in `wallaby/loci.py` (`part`, `detail`, and `read_part` and `read_row`, which read it back): the engine's ranking reads these rows to count the pairs that count (see
the checks), so a change to the layout must change them together; a test makes `detail` and the ranking agree.

`detail` is what the page draws the reads of an insertion from (Human | Donor | Human), so not every locus can keep it: 300 do, and the others have `[]`.
The loci of the insertions come first, in the order of their rank, and those of confirmed and probable insertions, and of those that the checks lowered from there (`held`),
keep theirs even beyond the 300; loci that make no insertion follow, by score (`keep_reads` in `wallaby/results.py`). Documents written before that kept the 300 loci with the highest score.

What `detail` does not say, and a page therefore cannot show: which of the two reads (R1 or R2) a part belongs to, which donor sequence a donor part lies on in older
documents saved before multi-contig donor parts carried a 6th element, parts on other chromosomes than the locus's own, how sure the aligner is of each part, and the bases, qualities and CIGAR of the reads.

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
