# The human genome as recipient, and what the donors may not share with it

A read that joins a donor to the human genome says something only if the donor is not already in the human genome. Two things follow, and both are
checked by code, not by eye.

## The recipient file

`data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz` is UCSC's hg38 analysis set (`hg38.analysisSet.fa.gz`, 949,157,663 bytes, md5
`6d3c82e1e12b127d526395294526b9c8`, from `hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/`) without its last record, **chrEBV**.
That record is the Epstein-Barr virus genome, which UCSC adds as a decoy. EBV is one of the donors here, so leaving it in the recipient would make every EBV
read align to "human" as well, and every EBV junction read a join between a donor and a recipient that are the same sequence. `tools/check_human.py`
finds this at once (it was the first thing it found), and `tests/test_check_human.py` keeps a made-up chrEBV in a test. The file has 194 contigs
(chr1 to chr22, X, Y, M and the unplaced and unlocalised scaffolds) and no alternate haplotypes or decoys. The annotation is GENCODE v50 basic
(`gencode.v50.basic.annotation.gtf.gz`, 79,970,394 bytes, md5 `11e77cf1d4b78b43f57d608e3f7f2202`). Both files are fetched on request and are not in git.
The run reads `gencode.v50.genes_exons.gtf.gz` instead, made from it by `outputs/overnight/slim_gencode.sh`: only the gene and exon lines, each with only the gene's
name in the last column. The engine uses nothing else, and the file loads in 4 s and 1.3 GB instead of 15 s and 4.9 GB.

## The donors

Everything in `data/ref_genomes/screen/donors.fa` (the viruses and the transposons that exist only in other organisms) is read against the recipient before a run,
by `tools/make_donor_library.py`, in three steps:

1. **Exact k-mers.** `tools/mask_library.py -k 25` marks every 25-mer of a donor that occurs anywhere in the recipient, on either strand, and replaces it by `N`.
   A donor with more than 2% of its (not low-complexity) 25-mers in the recipient is left out: it is a relative of a human element. 25 is the shortest k at which a
   25-mer of a 1 Mb library is not in 3.1 Gb of genome by chance (6e-6 per k-mer); at k = 20 the chance rate is 0.6% and 10 to 29% of each virus would be masked.
2. **Alignment.** Every window of 150 bases of the recipient (every 100) is aligned to the masked library with bwa and the engine's own settings
   (`tools/check_human.py`). A stretch that aligns over 35 bases or more with at most 10% wrong is a stretch the recipient has with a few differences, which no exact
   k-mer finds; it is masked too. This repeats until nothing aligns. A 35-base match happens by chance in a library of 1 Mb about 4 times in a million genomes, so what aligns is real.
3. **A last look.** The library as written is read against the recipient once more, and the build fails if a single 25-mer is shared.

What was done to each donor is in `donors.human.tsv` and `donors.human.intervals.tsv` beside the library (per donor: k-mers, how many are shared, bases masked, kept,
masked or removed; per masked stretch: where it is, how many copies the genome has and one place it was found), and says so in the donor's facts on the Library page
("N bases (x%) are also in the human genome ... so they are masked"). Masked bases are `N`, so no read can be taken from them and the gene coordinates do not change.

## Why this matters, in numbers

On 4.0 million read pairs drawn from hg38, which contain no virus, the unmasked library of 13 viruses keeps 24,507 pairs at the scan's lowest score: HPV16 gets
10,866 of them and HPV18 5,159, nearly all from one simple repeat each (`TTTTTTTTTTTGTTTGTTTGTTTGTTTTTT` in HPV16), and HHV-6A and B 6,368 through their telomere
repeats. In a 30x genome that is about 1.8 million pairs, and every sample would seem to hold those viruses. With the viruses masked 3,992 pairs remain, 71 of them HPV16
and 86 HPV18, and one scores 30 or more. Unmasked, 72 candidate transposons let 7.6% of all human pairs through the gate, because the mouse and rat elements resemble human
ones; masked, 0.67% do (measurements by `tools/gate_bench.py`, see `docs/gpu.md`).

That is also why the Screen counts a donor as present only from reads that align with a score of 30 or more (`PRESENCE_SCORE`): a human genome has about 520,000 pairs that
reach 20 and about 150 that reach 30 once the donors are masked. The weaker alignments are kept for the junctions, where a 20 to 29 base overhang is the evidence, and are
shown beside the count as `weak`.

## Running the check yourself

    python tools/check_human.py data/ref_genomes/screen/donors.fa data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz --threads 8
    python tools/check_human.py LIBRARY.fa HUMAN.fa.gz --human-index PATH/TO/BWA/INDEX   # and every window of the library against the genome

It prints PASSED when no window of the genome aligns to the library (and, with `--human-index`, no window of the library to the genome), and otherwise lists what was found
and where, with the exit status 1. It takes about 4 minutes with 6 threads.
