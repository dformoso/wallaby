# Can the graphics card speed Wallaby up?

22 December 2026. Figures were measured on this PC (Ryzen 9 9950X3D with 16 cores and 32 threads, GeForce RTX 5080 with 16 GB, Windows 11, Docker Desktop on WSL2) unless a source is given or they are called estimates. `tools/gate_bench.py` repeats them.

## Short answer

**The card is faster at two parts of reading through a genome. That does not make a Wallaby run faster, because a small filter on the CPU does far more than the card could.**

- **The slow part was doing too much.** The classic scan trims every read and aligns it to the donor, although only about 1 pair in 100 has anything to do with it. A first look at the raw reads on the CPU (`wallaby/gate.py`, "the gate") drops the rest before anything else happens. It lost no pair in any test, and takes the scan from 45 CPU seconds per million pairs to about 1.5. A genome at 30x (300 million pairs) then needs about 8 minutes of CPU time instead of almost 4 hours, and is through in a little over two minutes.
- **The card can do the gate's work too.** For 4 million pairs it needs 1.1 seconds, where four CPU threads need 1.7 to 2.3. Nine tenths of that is unpacking gzip. But under Windows the card can only unpack a file that fits in its memory whole, and the reads of a genome do not.
- **The card is best at looking reads up in a large library.** For your library of 79 viruses and transposons it is 1.3 times as fast as eight CPU threads. For one four times as large it is more than twice as fast, for one sixty times as large four times. The next section says what that means for your screen.
- **With the gate the internet line sets the pace,** not the CPU and not the card. Thirty genomes take about 4 hours on a line of 1 Gbit/s, nearly all of it downloading.

So the earlier claim that "no stage benefits from the GPU" was wrong as it stood: two stages do. The advice that came with it, not to use the card for Wallaby, still holds, but for another reason than the one given. Unpacking is only 1% of the classic scan. Trimming and aligning are the other 99%, and the gate removes nearly all of that.

## For the screen of all donors against all samples

You plan to check every genome against one library of donors: known viruses that insert themselves, and known transposons that are not human. **Would the card be good for that? It would look the reads up faster. But for this library that saves about 4 minutes on thirty genomes, and their download takes hours. It is not worth building now: the gate on the CPU checks the whole library in one pass.**

### How large such libraries are

| Library | Bases | Stretches to look for | Shortest match | The gate's filter | Fits in |
|---|---|---|---|---|---|
| One HIV-1 | 9,000 | 18,000 | 15 bases | 0.25 MB | the CPU's cache |
| **Your library: 13 viruses, 66 transposons** | 1.04 million | 1.8 million | 19 | 16 MB | the CPU's cache |
| All curated families of Dfam that are not human | about 60 million | about 120 million | 22 | 1 GB | main memory, or the card |
| All viruses in RefSeq | 584 million | 1.2 billion | 23 | 2.3 GB, packed tighter | main memory, or the card |
| All of Dfam | about 7 billion | about 14 billion | 25 | 28 GB, packed tighter | neither |

Each base begins one stretch on each strand. The larger the library, the longer a match has to be to mean anything; the pipeline chooses that by itself.

The size for RefSeq is NCBI's own count (release 238, November 2026) [16]. Dfam 4.0 gives no total. It has 30,646 curated families, 1,403 of them found in humans, and 7.6 million families in all [17]. Their average length comes from 1,000 of each kind that I picked across its public list, so the 60 million may be wrong by 10% and the 7 billion by 30%.

### What human DNA does to the library

I drew 4 million read pairs evenly from the human genome (hg38). There is no donor in them, so whatever a scan keeps is noise that comes back in every sample.

| Library | Pass the gate | Kept by the scan | With a score of 30 or more |
|---|---|---|---|
| The 13 viruses as published | 1.01% | 24,507 pairs | 193 |
| The same and the 72 transposons first chosen | 7.56% | 238,368 | 12,299 |
| **Your library, without what the human genome has too** | **0.63%** | **6,952** | **2** |

- **Why it was so much.** HPV16 and HPV18 took two thirds of the pairs for the 13 viruses, nearly all because of one simple repeat in each that human DNA is full of. Among the transposons it was simple repeats again, and mouse and rat elements that resemble human ones.
- **What was done.** `tools/make_donor_library.py` now masks every stretch of 25 bases that the human genome has too, and leaves out a donor with more than 2% of them. That took 0.6% of the bases and six transposons.
- **What is left** are short matches by chance. In a whole genome that makes about 520,000 pairs, of which about 150 score 30 or more (scaled up). So only pairs with 30 or more should count as a sign of a donor.
- **HHV-6A and HHV-6B are near twins.** Many reads fit both equally well, and the aligner then picks one at random. Count the two together.

### Is anything lost, and what does it cost?

- **Nothing is lost.** From 13.8 million pairs, simulated and human, the classic scan keeps 51,972 for the 13 viruses or for your library. The gate stops none of them. Of 122 candidate insertions 121 come out the same. The edge of the other one moves, because HIV-1 begins and ends with the same bases and some reads fit both ends.
- **The gate costs about 1.2 CPU seconds per million pairs,** against 1.0 for one virus. The classic scan costs 51. This was measured with the 13 viruses; your library needs a filter of the same size. A genome takes a little over two minutes with four threads (scaled up from 4 million pairs).

### Where the card starts to win

| Library | Look-ups, CPU with 8 threads | Look-ups, card with copying | Card against CPU | Reading 30 genomes, CPU only | The same, with look-ups on the card |
|---|---|---|---|---|---|
| One HIV-1 | 16.8 | 14.9 | 0.9 | 9 min | 7 min |
| **Your library** | 11.2 | 15.0 | **1.3** | 11 min | 7 min |
| One twice as large | 10.7 | 15.0 | 1.4 | 15 min | 7 min |
| Curated Dfam, not human | 2.8 | 11.5 | **4.2** | about 17 min | 7 min |
| All viruses in RefSeq | about 2.7 | about 11 | about 4 | about 17 min | 7 min |

Look-ups are in billions of bases a second, from the curve [further below](#looking-reads-up-by-the-size-of-the-library). The minutes are for 30 genomes of 300 million pairs, with all 16 cores at work and nothing else running. The row for your library was measured with the 13 viruses, which need a filter of the same size. The minutes for the card and for the last two libraries are estimates. The steps after the gate come on top, up to 25 minutes for all thirty (estimate), with the card or without.

- **The card is twice as fast as eight CPU threads from about 4 million bases on, and four times from about 60 million. But it can only take over the look-ups.** Unpacking the files stays on the CPU and takes 6 of these minutes, so reading gets at most 2.5 times as fast, however large the library.
- **The download sets the pace in every row.** Thirty genomes take 255 minutes to arrive at 1 Gbit/s, and 102 at 2.5 Gbit/s.

### What would use the card well

A screen in two steps, for a library of tens of millions of bases or more:

1. **Look every read up in a large index on the card** that knows for each stretch which donor it comes from, and count the hits per donor. Kraken 2 and MetaCache work like this.
2. **Search for junctions only for the donors that have hits,** as Wallaby does now, with their pairs and an aligner index of only those donors.

To build: the index with donor numbers, a loop that feeds text to the card while the CPU unpacks the next piece, a count per donor with a threshold above chance, and the hand-over to the present steps. The look-ups themselves exist in `tools/gate_bench.py`.

- **Memory on the card (estimate):** about 15 bytes for each different stretch, both strands counted as one. That is 0.9 GB for the curated part of Dfam and 9 GB for all viruses in RefSeq. The card has 16 GB, of which between 1 and 15 GB were in use today. All of Dfam does not fit, unless only one stretch in ten or so is kept.
- **What it cannot do under Docker on Windows:** unpack the gzip files on the card. Doing that piece by piece needs a driver feature that is missing there. So the CPU goes on unpacking, one thread per file.

## Stage by stage

CPU seconds are per million pairs of 2x150 bases.

| Stage | CPU time, classic scan | With the gate | Best use of the card | What the card gains | Verdict |
|---|---|---|---|---|---|
| Download | none | none | none | nothing | sets the pace of a cohort |
| Unpack gzip | 0.6 s (inside fastp) | 0.6 s (inside the gate) | nvCOMP 6.1 | measured: one long gzip stream as fast as 1.3 to 2.4 CPU threads, blocks of 64 KB as fast as about 15 | no: a genome's file does not fit, and WSL2 cannot stream it |
| Find reads that touch the donor | (the aligner does it) | 0.2 s for one virus, 0.4 s for the 13 viruses | the same look-ups in the card's memory | measured: 20 to 60 times one CPU thread; with the text copied over, 0.9 to 1.3 times eight | no: too little left to gain |
| Trim and check, fastp | 20 s | 0.2 s, and 6 s once a sample | none found | | gone |
| Align to the donor | 25 to 31 s | 0.2 to 0.6 s | Parabricks might, not tried | | gone |
| Align what is left to the human genome | at most about 10 minutes a sample (estimate) | the same | Parabricks fq2bam | estimate: half a minute to a minute a sample | no |
| Evidence and loci | about 1 minute per million pairs kept | the same | none | | no |
| Index of the human genome | about 50 minutes, once | the same | libcubwt | cannot run: needs about 64 GB on the card | no: build or fetch it once |
| Look reads up in tens of millions of bases (not planned) | | | the gate's filter in the card's memory | measured: up to 4.2 times eight CPU threads | only then, and only to save CPU time |

## The gate

A pair matters only if one of its mates matches the donor. The aligner starts every match from at least 15 identical bases (its option `-k`; 19 for the library), and trimming only ever shortens a read. So a pair whose raw reads share no 15 bases with the donor can never come out of the scan, and there is no need to trim or align it.

The gate unpacks both files, packs each read to two bits a base, and looks at every fourth base for a stretch that the donor has too, three bases shorter than the shortest match. The donor's stretches are in a filter that is small enough for the CPU's cache. The few reads that seem to have one are then checked base by base for a full match. Pairs with a match in either mate go on, untrimmed and in their old order. The rest of the scan is the same as before.

### Is anything lost?

Both scans ran on the same reads, and everything they produced was compared.

| Reads | Donor | Pairs | Let through by the gate | Kept by the classic scan | Of these, stopped by the gate | Kept with the gate | Planted insertions seen, classic and with the gate |
|---|---|---|---|---|---|---|---|
| HPV16, 3 samples, 2x100 bases | HPV16 | 0.18 million | 0.87% | 788 | **0** | 788 | 5 and 5 |
| HPV16, 4 samples, 2x100 | HPV16 | 1.6 million | 0.78% | 6,102 | **0** | 6,102 | 18 and 18 |
| HPV16, 1 sample, 2x100 | HPV16 | 6.0 million | 0.74% | 19,331 | **0** | 19,331 | 4 and 4 |
| HIV-1, 1 sample, 2x150 | HIV-1 | 4.0 million | 0.80% | 12,708 | **0** | 12,708 | 5 and 5 |
| The 4 HPV16 samples again | 13 viruses | 1.6 million | 0.44% | 6,337 | **0** | 6,337 | 18 and 18 |
| The HIV-1 sample again | 13 viruses | 4.0 million | 0.43% | 13,601 | **0** | 13,601 | 5 and 5 |
| The 3 HPV16 samples again | your library | 0.18 million | 0.56% | 801 | **0** | 801 | 5 and 5 |
| Human DNA, no donor in it, 2x150 | HIV-1 | 4.0 million | 1.26% | 288 | **0** | 598 | none planted |
| The same | 13 viruses | 4.0 million | 1.01% | 24,281 | **0** | 24,507 | none planted |
| The same | your library | 4.0 million | 0.63% | 6,952 | **0** | 6,952 | none planted |

These are runs with plain `bwa` in both scans, so that nothing but the gate differs. With bwa-mem2 the classic scan keeps fewer pairs: 18 fewer in the first four rows, 270 fewer in the HIV-1 sample against the 13 viruses. A fault in bwa-mem2 causes that, described below.

Nothing was lost, in 29 million pairs. Four things can still differ, and none of them comes from a missing pair:

- **More pairs in human DNA.** bwa lets matches below its minimum score of 20 through when it believes that two mates belong together. It judges that from the other pairs, and without a donor these match only by chance. All but 5 of the 536 extra pairs score below 20.
- **Ties.** When a read fits two places equally well, bwa picks one by a number it makes from the read's position in the stream, and that changes when reads are left out. Adding one unrelated pair to the classic scan does the same: it moved 6 of 19 loci by one pair.
- **Mapping quality.** bwa estimates the length of the fragments anew for each batch of 100 million bases, so a few pairs get another flag or quality. With a fixed fragment length this disappears.
- **Masked bases.** Where a library is masked with N, the aligner puts random bases, and the classic scan keeps some pairs that match only those: 25 more in the last row. The gate leaves them out, as it should.

bbduk (BBMap 40.07), an established program for this job, keeps exactly the same pairs: all 31,986 of the HIV-1 sample.

### What it costs

| 2x150 bases, old-style qualities | HIV-1 | 13 viruses |
|---|---|---|
| Classic scan, CPU seconds per million pairs | 45 | 51 |
| **Scan with the gate, CPU seconds per million pairs** | **1.4** | **1.8** |
| of which the gate | 1.0 | 1.3 |
| The same two for NovaSeq-like reads | 1.1 and 0.6 | 1.3 and 1.0 |
| fastp's first look, CPU seconds, once a sample | 6 | 6 |
| Classic scan of 4 million pairs | 97 s with 4 threads | 39 s with 8 threads |
| The gate on 4 million pairs, 4 threads | 1.7 s | 2.3 s |
| bbduk instead of the gate, CPU seconds per million pairs | 4.9 | not measured |

Starting up is included, which counts for less in a whole genome. The PC was 11 to 55% busy with other work during these runs. When it is fully busy, everything takes about half as much CPU time again. Human DNA costs a little more than these simulated reads, because more of it passes: about 1.5 CPU seconds per million pairs for HIV-1 (estimate).

- **Threads.** One thread per file does nearly everything, because a gzip file can only be unpacked from start to end. Two threads halve the time, four take a little more off, and more do nothing. To use the whole PC, run several samples at once.
- **Unpacking is the ceiling.** ISA-L, the library that fastp also uses, unpacks 1.1 to 2.4 GB of text a second on one thread. That is half to two thirds of the gate's CPU time for one virus, and a third to a half for the 13 viruses. `rapidgzip` needs four to eight threads to be as fast, and four to five times the CPU time. `gzip` and `pigz` need five to eight times as much as ISA-L.
- **Memory:** 170 MB for one virus, 230 MB for the 13 viruses.

The gate also counts what fastp can no longer see: reads, bases, GC, Q30, quality at each base, and the share of duplicates. On 4 million pairs it agreed with fastp on GC (40.7%), Q30 (72.0%) and duplicates (7.9% against 8.0%).

### Donors it suits less

Matches by chance grow with the size of the donor. With 15 bases, HIV-1 (9 kb) lets 0.5% of random pairs through, a genome of 30 kb 1.5%, and one of 160 kb such as HHV-6 about 8%. That costs time and changes no result. The pipeline therefore asks for a longer match when the donor is larger, at the price of the shortest matches. For a virus that differs from its reference in 1 base of 10 that price is small: with 19 bases the scan still kept 98% of the pairs on it, with 15 it kept 99%.

A donor that ends in a run of A, as `wuhan-hu-1.fa` does, lets through every human read with 15 A in a row, so cut that end off or mask it. LINE-1 makes up 17% of the human genome, so the gate cannot drop much there.

## Two faults in bwa-mem2

bwa-mem2 aligns reads in batches of 512. When a whole batch holds exactly one exact match of the minimum length or more, the read with that match is reported as unmatched. The cause is the condition `pos < num_smem - 1` in the function `mem_chain_seeds` in `src/bwamem.cpp` (line 761 in version 2.2.1, line 835 in 2.3 and in the current source). In a test with 200 such batches bwa placed all 200 reads and bwa-mem2 placed 3. With two or more matches in a batch both placed all. I found no report of it.

With a human genome every batch has thousands of matches, so nobody would notice. Here the reference is a virus and almost no read matches. The reads at risk are those with a single short match. How many pairs that would cost, in simulated reads:

- **One virus:** of the 40 pairs across the ends of a provirus at 30x, the classic scan would lose fewer than 0.01 on average. If the virus differs from its reference in 1 base of 10, it loses 0.2% of all pairs on it. No earlier result is wrong because of that.
- **The 13 viruses:** 2.7% of the pairs on such a virus.

Behind the gate nearly every batch is full of matches, so this can only strike in the last batch of a file.

The second fault is known. A read that begins at base 2 to 5 of the first sequence in the index is placed at base 1, with a hundred false mismatches. bwa-mem3 has corrected it and describes it as a look-up that "drops" its count at the start of the index [15]. In the HIV-1 sample it moved the edge of one planted insertion by four bases.

Plain `bwa` has neither fault. The pipeline now uses it behind the gate, where it costs nothing, because so few reads are left.

## The card, part by part

### The whole gate on the card

Four million pairs, from the gzip files in memory to a yes or no for each pair. It keeps the same pairs as the CPU, from the same text.

| Step, one file of 4 million reads | HIV-1, old-style qualities | HIV-1, NovaSeq-like | 13 viruses, old-style |
|---|---|---|---|
| Copy the file to the card | 42 ms | 20 ms | 42 ms |
| Unpack | 480 ms | 434 ms | 478 ms |
| Find the lines | 10 ms | 10 ms | 10 ms |
| Look up every read | 8 ms | 8 ms | 4 ms |
| **Both files, in one go** | **1.08 s** | **0.95 s** | **1.07 s** |
| The CPU gate with four threads, for comparison | 1.7 s | 1.0 s | 2.3 s |

The CPU's time includes starting up and writing the pairs out, the card's does not. The first two columns were measured with an earlier filter.

For finding the lines and looking up the reads of one file, one CPU thread needs 0.4 s for one virus and 0.9 s for the 13 viruses. The card needs less than 0.02 s. That is where it shines, but it is a small part of the work.

### Looking reads up, by the size of the library

Each read is looked up at every fourth base in the gate's own filter. Both sides use the same filter and gave the same answers. Speeds are in billions of bases a second.

| Filter | Stretches in it | A library of about | CPU, 1 thread | CPU, 8 threads | Card, look-ups only | Card, with copying | Card with copying, against 8 threads |
|---|---|---|---|---|---|---|---|
| 0.25 MB | 33,000 | 16,000 bases (HIV-1 has 9,000) | 4.6 | 16.8 | 113 | 14.9 | 0.9 |
| 1 MB | 131,000 | 66,000 | 3.8 | 14.2 | 111 | 14.9 | 1.0 |
| 4 MB | 524,000 | 262,000 | 3.2 | 12.3 | 113 | 14.9 | 1.2 |
| 16 MB | 2.1 million | 1 million (your library) | 1.3 | 11.2 | 114 | 15.0 | **1.3** |
| 32 MB | 4.2 million | 2 million | 0.8 | 10.7 | 114 | 15.0 | 1.4 |
| 64 MB | 8.4 million | 4 million | 0.8 | 6.0 | 53 | 13.0 | **2.2** |
| 128 MB | 17 million | 8 million | 0.7 | 4.0 | 39 | 12.0 | **3.0** |
| 256 MB | 34 million | 17 million | 0.6 | 3.2 | 36 | 11.6 | **3.6** |
| 512 MB | 67 million | 34 million | 0.6 | 3.0 | 35 | 11.5 | **3.8** |
| 1 GB | 134 million | 67 million (curated Dfam) | 0.6 | 2.8 | 35 | 11.5 | **4.2** |

- **Break-even** is at about 130,000 stretches, or seven HIV-1. The card is clearly ahead from about 8 million on, where the filter no longer fits in the CPU's cache.
- **For one virus the card gains nothing,** as expected. It hardly loses either.
- **For large libraries the gain is smaller than expected.** The look-ups alone are 13 times as fast, but copying the text over takes most of the time and leaves 4.
- **A filter of 2 GB was not measured:** it did not fit in the test container. The curve is nearly flat by then.

### Unpacking gzip

The RTX 5080 has no hardware for it. NVIDIA lists the decompression engine only for B200, B300, GB200 and GB300 [1], and the driver reports none here. nvCOMP does it in software, and since version 5.2 (April 2026) [2] it can also work on one long gzip stream in many places at once.

| Text per second | Old-style qualities | NovaSeq-like | 2x100, HPV16 |
|---|---|---|---|
| Card, one long stream | 2.8 GB | 3.1 GB | 2.8 GB |
| CPU, ISA-L, one thread | 1.2 GB | 2.4 GB | 1.1 GB |
| Card, blocks of 64 KB (BGZF style) | 17 GB | 39 GB | 18 GB |

Two limits keep this out of reach here. nvCOMP needs the whole file and its text in the card's memory, and one read file of a 30x genome holds about 100 GB of text. Its way around that, unpacking in pieces, needs a feature of the driver that is "unavailable on, e.g., Windows and WSL2" (its header `streaming_gzip.hpp`). On a Linux PC it could work; I could not test that.

If reads ever come in blocks (BGZF, as in BAM files), the card unpacks as much as 15 CPU threads. The disk would then be the limit.

### Aligning to the human genome: Parabricks

NVIDIA's Parabricks has bwa-mem for the card (`fq2bam`). Version 4.8 is a free download, supports this generation of cards, and asks for 16 GB on the card [3, 4]. NVIDIA gives 6 minutes for a 30x genome on a DGX [4], and 7 to 32 minutes with two smaller cards (coverage not stated) [5]. Even for one card it advises 100 GB of memory. This PC has 64, and WSL2 is not mentioned. A user with an RTX 4090 and 64 GB ran into memory failures in 2024 [6]. I did not try it, because there is little to gain:

- Only pairs that touch a donor are aligned to the human genome. In simulated samples full of donor reads that is 0.3% of all, about a million pairs. bwa-mem3, a faster relative of bwa-mem2, aligns 5 million human reads or pairs (its page does not say which) in 93 to 154 s with 16 threads [7]. A million pairs would take half a minute to a minute, and that is all a card could save.
- In a sample without a donor it is less: about 520,000 pairs with your library, 45,000 with HIV-1 alone (scaled up from 4 million pairs of human DNA).

Aligning every read to the human genome would be a different feature, for coverage or small variants. With 16 CPU threads it would take 1.5 to 5 hours a genome (estimate from the same figures), so there a card could pay off. Wallaby's results do not need it.

### The rest

- **Index of the human genome.** libcubwt needs 20.5 bytes of the card's memory per base [8], about 64 GB for one strand. bwa-mem3 builds with several threads but needs about 72 GB of memory [9]. NCBI offers a ready bwa index of its GRCh38 analysis set (3.4 GB) [10]. That would save the 50 minutes, if its genome file is used as well.
- **Telling species apart.** MetaCache-GPU answers up to 6 times as fast as Kraken2 does on the CPU (2021) [11]. That fits the table above.
- **Duplicates.** The gate now estimates them itself, within the time given above.

## Thirty genomes

An estimate from the figures above (`gate_bench.py model`): 30 samples of 300 million pairs, 60 GB each as gzip files. Published sizes are 55 to 70 GB [12, 13]. Steps overlap, so the slowest sets the pace.

| Line | Download, one sample | All 30, classic scan | All 30, with the gate | What sets the pace, with the gate |
|---|---|---|---|---|
| 100 Mbit/s | 85 min | 42.6 h | 42.6 h | the line, CPU 1% busy |
| 1 Gbit/s | 8.5 min | 7.3 h (the CPU sets the pace) | **4.3 h** | the line, CPU 13% busy |
| 2.5 Gbit/s | 3.4 min | 7.3 h (the CPU sets the pace) | **1.7 h** | the line, CPU 31% busy |

- One sample takes about two minutes to scan and is done long before the next has arrived. The CPU would become the limit at 7 to 8 Gbit/s. The card never would, as it has nothing to do.
- The table assumes a line that is always full. The archive may well send more slowly than a fast line can take.
- **What would help is fewer bytes.** NCBI's SRA Lite files are about 60% smaller, because they hold one quality for a whole read instead of one per base [14]. Quality trimming would then do nothing useful, and unpacking them takes another program. Not tested.
- **Disk.** The gate also reads from pipes (there is a test for it), so reads could pass through it while they arrive and never be stored. A genome would then need about 1 GB of disk instead of 60. A download that breaks off would have to continue without a gap, which is not built.

## How the scan uses the gate

`wallaby/pipeline.py` does this by default (`--gate auto`). `first_look()` and `behind_the_gate()` in `tools/gate_bench.py` are the example it follows.

1. The gate gets the FASTA file that the aligner's index was built from, because circular donors are extended there, and the same `-k` as the aligner.
2. fastp first reads some pairs from the files themselves. It looks for adapters only then, not when it reads from a pipe, so what it finds is passed on. The size of the fragments also comes from this. 200,000 pairs gave the same answers as a million, at a third of the cost.
3. `--trim_poly_g` is added if the first read's name shows a two-colour instrument (NovaSeq, NextSeq). fastp does that by itself only when it reads files.
4. All figures of the whole sample come from the gate's stats file, because fastp now sees only what is left.
5. One scan gets two to six threads, and several run at once.

Without step 2 no pair was lost in seven samples, but in six of them 1 to 6 pairs were trimmed differently, and one planted insertion got other figures.

## What was not tested

- **Real sequencing runs.** The human reads here were drawn from the genome's sequence, with few errors and no adapters. Real ones also hold whatever else was in the tube, such as bacteria, and your library has bacterial transposons.
- Whether the archive's gzip files are one long stream. If they are in blocks, `curl -s -r 0-17 <file> | xxd` shows `BC` at bytes 12 and 13.
- Parabricks, unpacking in pieces on Linux, and anything with more than 8 threads.
- The memory of this PC runs at 4800 MT/s and is rated 6000. The setting is in the BIOS (EXPO). It might speed up steps that read a lot of memory.

## Repeating the measurements

From the project folder, in Git Bash. The container is thrown away at the end. `/lab/viruses` gets the 13 viruses as published; your library is `data/ref_genomes/screen/donors.fa`.

```
export MSYS_NO_PATHCONV=1
docker run -d --name gate-lab --gpus all --init -v "$(pwd -W):/w" -w /w -e PYTHONPATH=/w --entrypoint sleep dformoso/wallaby-engine:2026.12 infinity
docker exec gate-lab python tools/gate_bench.py data /lab
docker exec gate-lab python tools/make_donor_library.py /lab/viruses --no-mask --transposons none
docker exec gate-lab python tools/gate_bench.py exact outputs/sim-a outputs/sim-b outputs/sim-c /lab/sim --aligner bwa
docker exec gate-lab python tools/gate_bench.py exact outputs/sim-b /lab/sim --aligner bwa --donor /lab/viruses/donors.fa
docker exec gate-lab python tools/gate_bench.py human data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz /lab/human --donor /lab/sim/donor.fa /lab/viruses/donors.fa data/ref_genomes/screen/donors.fa
docker exec gate-lab python tools/gate_bench.py unpack /lab/old_R1.fastq.gz /lab/nova_R1.fastq.gz
docker exec gate-lab python tools/gate_bench.py speed /lab/old_R1.fastq.gz /lab/old_R2.fastq.gz --donor /lab/sim/donor.fa
docker exec gate-lab python tools/gate_bench.py speed /lab/old_R1.fastq.gz /lab/old_R2.fastq.gz --donor /lab/viruses/donors.fa
docker exec gate-lab python tools/gate_bench.py model
docker exec gate-lab python -m pytest tests/test_gate.py -q

docker exec gate-lab python -m venv --system-site-packages /lab/gpu
docker exec gate-lab /lab/gpu/bin/pip install cupy-cuda13x nvidia-nvcomp-cu13 "cuda-toolkit[cudart,nvrtc]==13.*"
docker exec gate-lab /lab/gpu/bin/python tools/gate_bench.py screen /lab/old_R1.fastq.gz
docker exec gate-lab /lab/gpu/bin/python tools/gate_bench.py card-gate /lab/old_R1.fastq.gz /lab/old_R2.fastq.gz --donor /lab/viruses/donors.fa
docker exec gate-lab /lab/gpu/bin/python tools/gate_bench.py gunzip /lab/old_R1.fastq.gz /lab/nova_R1.fastq.gz
docker rm -f gate-lab
```

The row with 72 transposons used one file made of `/lab/viruses/donors.fa` and `data/ref_genomes/transposons/candidates_unmasked.fa`. `exact` without `--aligner bwa` uses bwa-mem2 in both scans, and `--gated-aligner bwa` changes only the one behind the gate, as in the pipeline. `speed --bbduk PATH` adds bbduk, from bioconda's `bbmap`. Versions: CuPy 14.3.0, nvCOMP 6.1.0, driver 621.47, bwa-mem2 2.3, bwa 0.7.19, fastp 1.4.0, ISA-L 2.32.1, rapidgzip 0.16.2.

## Sources

All read on 22 December 2026.

1. NVIDIA, decompression engine FAQ: https://docs.nvidia.com/cuda/nvcomp/decompression_engine_faq.html
2. NVIDIA, nvCOMP release notes: https://docs.nvidia.com/cuda/nvcomp/release_notes.html
3. NVIDIA, Parabricks 4.8.0 requirements: https://docs.nvidia.com/clara/parabricks/v4.8.0/get-started/installation-requirements.md
4. NVIDIA, fq2bam 4.8.0: https://docs.nvidia.com/clara/parabricks/v4.8.0/tool-reference/tools/fq2bam.md
5. NVIDIA, Parabricks speeds by card: https://docs.nvidia.com/clara/parabricks/latest/gettingstarted/installationrequirements.html
6. NVIDIA forum, germline pipeline on an RTX 4090, June 2024: https://forums.developer.nvidia.com/t/lets-run-germline-pipeline-fq2bamfast-on-rtx-4090-24gb-vram-with-24-cores-cpu-and-64gb-ram/295527
7. bwa-mem3 speeds, runs of 20 June 2026: https://bwa-mem3.readthedocs.io/en/latest/performance/overview.html
8. libcubwt 1.6.3: https://github.com/IlyaGrebnov/libcubwt
9. bwa-mem3, building an index: https://bwa-mem3.readthedocs.io/en/latest/user-guide/indexing.html
10. NCBI, bwa index of the GRCh38 analysis set: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/
11. MetaCache-GPU: https://arxiv.org/abs/2106.08150
12. Illumina, size of a 30x genome: https://www.illumina.com/science/technology/development/genomic-data-compression.html
13. Genozip, example data sets: https://www.genozip.com/datasets
14. NCBI, SRA data formats: https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/
15. bwa-mem3, faults corrected (pull request 469): https://bwa-mem3.readthedocs.io/en/latest/whats-different/correctness.html
16. NCBI, RefSeq release 238, 9 November 2026, statistics: https://ftp.ncbi.nlm.nih.gov/refseq/release/release-statistics/RefSeq-release238.11092026.stats.txt
17. Dfam 4.0, May 2026, release notes: https://www.dfam.org/releases/current/relnotes.txt
