"""Makes up results documents to build and test the results page with. Nothing in them is a real finding.

    python tools/make_fixture.py FOLDER [--only cohort,running] [--seed 1]

writes FOLDER/<name>/results.json, in the layout of docs/results-format.md (version 3), and the page made from it,
FOLDER/<name>/index.html. Every document says meta.fixture = true, so its page carries a "not real results" banner.

    single      1 sample, 12 insertions of a circular donor of 7,906 bases
    trio        3 samples
    cohort      30 samples with HIV-1, about 150 insertions, genes hit again and again, places shared by samples
    empty       nothing found
    failures    some samples failed, and the run itself has a failure that belongs to no sample
    weak        nothing is confirmed or probable, only possible and weak calls
    running     a run that is still going, with its status.json
    rna         reads from RNA
    long        very long names and lists of genes
    unannotated no gene file was given, so no gene is named and none may be claimed absent
    multivirus  30 samples and six viruses of very different sizes at once (HBV, HPV16, HPV18, HTLV-1, MCPyV, EBV of 172 kb)
    transposons 12 samples and a donor of 40 short elements with long names
    screen      30 samples against 13 viruses and 100 transposon elements: most of the matrix is empty
    large       30 samples, 600 insertions and 1,500 loci, to time the page with

Read pairs are laid out around made-up joins and everything else is counted from them, so that a document agrees with
itself: the split reads that a picture shows are the split reads that the numbers count. The loci are then made into
the whole document by the engine's own wallaby.results.assemble (annotation, merging, chance, tiers, rank, reasons,
cautions, the tables of genes, hotspots and donor junctions, each sample's own tiers), so none of that is a copy of
the engine's rules. A few samples are noisy (tens of thousands of stray fragments), so that some places are not
significant. Genes sit about where they are in hg38, which is good enough for a layout and for nothing else.
"""
import argparse
import bisect
import json
import math
import random
import sys
import types
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
try:
    import numpy  # noqa: F401
except ImportError:
    # The engine's read filters need numpy as they are imported, and nothing here calls them. A stand-in lets this
    # script run with nothing but the standard library, as it always has.
    stand_in = types.ModuleType("numpy")
    stand_in.full = lambda size, value, dtype=None: [value] * size
    stand_in.int8 = stand_in.int32 = stand_in.int64 = stand_in.uint8 = None
    sys.modules["numpy"] = stand_in
from wallaby.loci import Calling, confidence, merge_samples  # noqa: E402
from wallaby.rank import rank_transfers  # noqa: E402
from wallaby.report import write_page  # noqa: E402
from wallaby.results import Findings, assemble  # noqa: E402

READ = 150  # bases of a read
SHORTEST = 20  # bases of a read that an aligner can place
CALLING = Calling()
SHOWN_LOCI = 300  # loci that keep their read pairs
KINDS = ["1Md_1Mr", "1Md_2Mr", "2Md_1Mr"]
RNA_NOTE = ("These reads come from RNA, so a join marks where a transcript passes from one genome into the other. "
            "The DNA insertion itself can lie some distance away, in an intron or beside the gene.")
CHROMOSOMES = [[f"chr{name}", length] for name, length in zip([*range(1, 23), "X", "Y", "M"], [
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636, 138394717, 133797422, 135086622,
    133275309, 114364328, 107043718, 101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468,
    156040895, 57227415, 16569])]
GENES = [(name, f"chr{chrom}", int(start), int(end)) for name, chrom, start, end in (line.split() for line in """
MCL1 1 150574551 150579738
ASH1L 1 155335268 155563162
PTPRC 1 198638457 198757476
ARID1A 1 26693236 26782104
FAF1 1 50437028 50960263
RERE 1 8352397 8848921
NOTCH2 1 119911553 120100779
DNMT3A 2 25227855 25342590
LRP1B 2 140231423 142131016
SPTBN1 2 54456317 54671445
STAT4 2 191029576 191151596
CD28 2 203706475 203738912
FHIT 3 59747277 61251452
CCR5 3 46370142 46376206
SMARCC1 3 47585269 47781893
FOXP1 3 70954708 71583978
RASA2 3 141487042 141612754
LPP 3 188153021 188890671
TET2 4 105145875 105279816
FBXW7 4 152321261 152536095
NSD1 5 177133205 177300213
PIK3R1 5 68215756 68301821
IL7R 5 35852695 35879603
BACH2 6 89926528 90296908
HIVEP1 6 12008762 12164999
FYN 6 111660332 111873452
IKZF1 7 50304716 50405101
KMT2C 7 152134922 152436005
CDK6 7 92604921 92836573
MYC 8 127735434 127742951
PVT1 8 127794533 128101253
RUNX1T1 8 91954967 92103286
NOTCH1 9 136494433 136546048
PTPRD 9 8314246 10613002
PAX5 9 36833269 37034268
ZMIZ1 10 79068966 79316528
GATA3 10 8045378 8075198
PACS1 11 66070272 66244747
KDM2A 11 67119263 67257938
ATM 11 108222804 108369102
CD44 11 35138870 35232402
FLI1 11 128686535 128813267
ETV6 12 11649674 11895377
KMT2D 12 49018975 49059774
FOXO1 13 40555667 40666641
RB1 13 48303744 48481890
KLF5 13 73054976 73077542
BCL11B 14 99169287 99272197
TRAF3 14 102777449 102911500
AKT1 14 104769349 104795751
TCF12 15 56918623 57299281
MGA 15 41621224 41774943
MRTFB 16 14071321 14266773
CREBBP 16 3725054 3880713
SMG1 16 18804853 18926408
NFATC3 16 68085366 68229259
ANKRD11 16 89267627 89490561
STAT5B 17 42199177 42276406
RPTOR 17 80544838 80966371
NF1 17 31094927 31382116
TANC2 17 62966235 63427699
GRB2 17 75318076 75405709
IKZF3 17 39757715 39864188
SMCHD1 18 2655738 2805017
ZNF407 18 74630720 75065671
DNMT1 19 10133346 10194953
KMT2B 19 35718019 35738878
NCOA3 20 47501887 47656877
TOP1 20 41028822 41124487
RUNX1 21 34787801 35049310
EP300 22 41091786 41180077
MAPK1 22 21759657 21867680
TNRC6B 22 40044817 40335808
STAG2 X 123960212 124422664
KDM6A X 44873188 45112779
ATRX X 77504880 77786233
UTY Y 13248379 13480673
""".strip().splitlines())]
OFTEN = ["BACH2", "MRTFB", "STAT5B"]  # hit again and again in the cohort


def more_genes(count, seed=5):
    """Made-up genes at made-up places, so that two samples seldom hit the same one by chance."""
    rng, found = random.Random(seed), []
    for number in range(count):
        chrom, length = rng.choices(CHROMOSOMES[:23], [each[1] for each in CHROMOSOMES[:23]])[0]
        start = rng.randint(2_000_000, length - 4_000_000)
        name = rng.choice(("ZNF", "TMEM", "KIAA", "FAM", "CCDC", "LINC0", "ARHGAP", "USP", "DENND", "ANKRD", "TTC", "WDR", "RNF", "TBC1D"))
        found.append((f"{name}{1000 + number}{rng.choice(('', '', '', 'A', 'B', '-AS1'))}", chrom, start, start + round(rng.lognormvariate(10.8, 1))))
    return found


CROWD = [*GENES, *more_genes(600)]


class FakeGenes:
    """The recipient's genes, answering the questions that the engine's own wallaby.annotate.Genes answers: which genes a
    stretch lies in, whether in an exon or only an intron, the nearest gene when between genes, and the models to draw. The
    exons are made up from the name of a gene, so that a gene is the same in every document."""

    def __init__(self, genes):
        self.table = defaultdict(list)  # chromosome: [(start, end, name, strand, exons)], by start
        for name, chrom, start, end in genes:
            rng = random.Random(name)
            self.table[chrom].append((start, end, name, rng.choice("+-"), self.exons(rng, start, end)))
        for rows in self.table.values():
            rows.sort(key=lambda row: row[:3])
        self.rows = [(chrom, row) for chrom, rows in self.table.items() for row in rows]

    @staticmethod
    def exons(rng, start, end):
        count = 2 if end - start < 3000 else max(3, min(16, round((end - start) / 18_000) + rng.randint(3, 7)))
        step, found = (end - start) / count, []
        for number in range(count):
            size = min(rng.randint(300, 1200) if number in (0, count - 1) else rng.randint(80, 330), max(40, int(step * 0.4)))
            low = start if number == 0 else end - size if number == count - 1 else round(start + (number + rng.uniform(0.1, 0.5)) * step)
            found.append([low, low + size if number < count - 1 else end])
        return found

    def has(self, chrom):
        return chrom in self.table

    def overlapping(self, chrom, start, end):
        return [row for row in self.table.get(chrom, ()) if row[0] <= end and row[1] >= start]

    def nearest(self, chrom, position):
        rows = self.table.get(chrom)
        if not rows:
            return None
        away = lambda row: max(row[0] - position, 0) + max(position - row[1], 0)  # noqa: E731
        best = min(rows, key=away)
        return best[2], away(best)

    def context(self, chrom, start, end):
        genes = self.overlapping(chrom, start, end)
        if genes:
            in_exon = any(low <= end and high >= start for row in genes for low, high in row[4])
            return {"genes": list(dict.fromkeys(row[2] for row in genes)), "where": "exon" if in_exon else "intron"}
        found = {"genes": [], "where": "intergenic"}
        near = self.nearest(chrom, (start + end) // 2)
        if near:
            found["nearest"], found["distance"] = near
        return found

    def models(self, chrom, start, end, flank=100_000, limit=3):
        rows = self.table.get(chrom, [])
        found = self.overlapping(chrom, start, end)
        if not found:
            before, after = [row for row in rows if row[1] < start], [row for row in rows if row[0] > end]
            near = ([max(before, key=lambda row: row[1])] if before else []) + ([min(after, key=lambda row: row[0])] if after else [])
            found = [row for row in near if min(abs(start - row[1]), abs(row[0] - end)) <= flank]
        return [{"name": row[2], "start": row[0], "end": row[1], "strand": row[3], "exons": [list(each) for each in row[4]]}
                for row in found[:limit]]


@dataclass(frozen=True)
class Donor:
    name: str
    length: int
    circular: bool
    genes: tuple  # (name, start, end, kind) or (name, start, end, kind, parts)
    contig: str
    ends: tuple  # the donor bases at which an insertion of the whole donor starts and stops, or () when there are none
    after_end: int = 1  # the base that follows the last one in an insertion
    before_start: int = 0  # and the one that comes before the first; 0 for the last base
    kind: str = "virus"  # "virus", "transposon" or "donor"
    info: tuple = ()  # what the library knows of it, as ((fact, value), ...)

    def track(self):
        """The donor's annotation as the engine's read_gene_track gives it, by start."""
        return [{"name": name, "contig": self.contig, "start": start, "end": end, "strand": "-" if kind == "gene" and (start // 100) % 4 == 3 else "+", "kind": kind, **({"parts": [list(each) for each in rest[0]]} if rest else {})}
                for name, start, end, kind, *rest in sorted(self.genes, key=lambda each: each[1:3])]

    def at(self, base, step, offset):
        """The donor base `offset` bases away from a join at `base`, going up (step 1) or down (-1)."""
        there = base + step * offset
        if there > self.length:
            return self.after_end + there - self.length - 1
        return there + (self.before_start or self.length) if there < 1 else there


HPV16 = Donor("HPV16", 7906, True, (
    ("E1", 1, 1950, "gene"), ("E2", 1892, 2989, "gene"), ("E1^E4", 1, 2756, "gene", ((1, 16), (2494, 2756))), ("E5", 2986, 3237, "gene"),
    ("L2", 3373, 4794, "gene"), ("L1", 4775, 6292, "gene"), ("E6", 7125, 7601, "gene"), ("E7", 7604, 7900, "gene")), "NC_001526.4", ())
# The reference is the RNA form of the genome: R-U5 at the start and U3-R at the end, with no complete LTR. In a provirus the host
# meets the virus at base 8,632 (the start of the 5' LTR) and at base 180 (the end of the 3' LTR), so an insertion of the whole
# virus begins at 8,632 and stops at 180, and the stretch between them "the short way round" runs over the end of the reference.
HIV = Donor("HIV-1", 9181, False, (
    ("gag", 336, 1838, "gene"), ("pol", 1631, 4642, "gene"), ("vif", 4587, 5165, "gene"), ("vpr", 5105, 5341, "gene"),
    ("tat", 5377, 7970, "gene", ((5377, 5591), (7925, 7970))), ("rev", 5516, 8199, "gene", ((5516, 5591), (7925, 8199))),
    ("vpu", 5608, 5856, "gene"), ("env", 5771, 8341, "gene"), ("nef", 8343, 8714, "gene"),
    ("R-U5", 1, 180, "LTR"), ("U3-R", 8632, 9181, "LTR")), "AF033819.3", (8632, 180), 98, 9084)


def sequence_of(donor):
    """Made-up bases of the stated length: the same ones every time, a little richer in A and T, as a virus's are."""
    rng = random.Random(f"bases {donor.contig}")
    return "".join(rng.choices("ACGT", weights=(30, 20, 21, 29), k=donor.length))


def contig_of(donor):
    return {"name": donor.contig, "label": donor.name, "kind": donor.kind, "length": donor.length, "circular": donor.circular}


def library_of(donors):
    """The library as the engine writes it: each sequence with what is known of it and its bases (made up here, and said so)."""
    return [{**contig_of(each), "info": {"Accession": each.contig, "Length": f"{each.length:,} bases", **dict(each.info),
                                         "Source": f"https://www.ncbi.nlm.nih.gov/nuccore/{each.contig.split('#')[0]}", "Made up": "random bases of the stated length, not the real sequence"},
             "sequence": sequence_of(each)} for each in donors]


HBV = Donor("HBV", 3215, True, (("S", 155, 835, "gene"), ("X", 1374, 1838, "gene"), ("C", 1816, 2454, "gene"), ("P", 2307, 3215, "gene"), ("PreS1", 2848, 3215, "gene")), "NC_003977.2", ())
HPV18 = Donor("HPV18", 7857, True, (
    ("E6", 105, 581, "gene"), ("E7", 590, 886, "gene"), ("E1", 914, 2887, "gene"), ("E2", 2817, 3914, "gene"), ("E1^E4", 914, 3626, "gene", ((914, 929), (3358, 3626))),
    ("E5", 3921, 4172, "gene"), ("L2", 4287, 5714, "gene"), ("L1", 5559, 7136, "gene")), "NC_001357.1", ())
# The reference holds a whole provirus, a long terminal repeat at each end, so an insertion of the whole virus runs from base 1 to the last one
HTLV1 = Donor("HTLV-1", 9032, False, (
    ("5' LTR", 1, 754, "LTR"), ("gag", 802, 2085, "gene"), ("pro", 2020, 2679, "gene"), ("pol", 2630, 5206, "gene"), ("env", 5203, 6669, "gene"),
    ("rex", 7240, 8250, "gene", ((7240, 7357), (7933, 8250))), ("tax", 7240, 8905, "gene", ((7240, 7357), (7933, 8905))), ("3' LTR", 8279, 9032, "LTR")), "NC_001436.1", (1, 9032))
MCPYV = Donor("MCPyV", 5387, True, (
    ("ST", 196, 757, "gene"), ("LT", 196, 2910, "gene", ((196, 547), (800, 2910))), ("VP2", 3300, 4410, "gene"), ("VP1", 4000, 5260, "gene")), "NC_010277.2", ())


def epstein_barr():
    """EBV: 172 kb, so long that a gene is a few pixels wide on the page. The genes are placed about where the real ones lie."""
    rng, found, length = random.Random("EBV"), [], 171_823
    names = ("EBNA-LP", "EBNA2", "EBNA3A", "EBNA3B", "EBNA3C", "EBNA1", "LMP1", "LMP2", "BZLF1", "BRLF1", "BALF5", "BXLF1", "BKRF4", "BNRF1", "BRRF1",
             "BDLF3", "BGLF4", "BLLF1", "BMRF1", "BHRF1", "BCRF1", "BFRF3", "BcLF1", "BVRF2", "BDRF1", "BSLF1", "BBLF4", "BOLF1", "BPLF1", "BXRF1")
    start = 1500
    for number, name in enumerate(names):
        size = rng.randint(600, 4200)
        if start + size > length - 200:
            break  # no room is left for another gene
        end = start + size
        parts = ((start, start + size // 3), (start + size // 2, end)) if name in ("EBNA-LP", "LMP2", "EBNA2") else None
        found.append((name, start, end, "gene", *([parts] if parts else [])))
        start = end + rng.randint(-300, 9000)  # some neighbours overlap, as the real ones do
    return tuple(found)


EBV = Donor("EBV", 171_823, False, epstein_barr(), "NC_007605.1", ())
VIRUSES = [HBV, HPV16, HPV18, HTLV1, MCPYV, EBV]
VIRUS_POPULARITY = [8, 3.5, 2.5, 2, 1.5, 2]  # HBV is the commonest, as in a cohort of liver cancers


def transposon_library():
    """40 short elements, as a library of transposons has them: SINEs and LINEs, retrovirus-like elements and DNA transposons. The names are
    long, as the names of such libraries are (the label is what the page calls each one)."""
    table = [
        ("AluY", "SINE/Alu", 311), ("AluSx", "SINE/Alu", 282), ("AluSz", "SINE/Alu", 281), ("AluJb", "SINE/Alu", 283), ("AluSg", "SINE/Alu", 282), ("MIR", "SINE/MIR", 262),
        ("MIRb", "SINE/MIR", 262), ("SVA_D", "Retroposon/SVA", 1397), ("SVA_E", "Retroposon/SVA", 1405), ("SVA_F", "Retroposon/SVA", 1400),
        ("L1HS", "LINE/L1", 6064), ("L1PA2", "LINE/L1", 6128), ("L1PA3", "LINE/L1", 6105), ("L1PA4", "LINE/L1", 6050), ("L1PA5", "LINE/L1", 6022),
        ("L1PB1", "LINE/L1", 6000), ("L1M4", "LINE/L1", 3500), ("L2a", "LINE/L2", 3300), ("CR1-3_Mam", "LINE/CR1", 2200),
        ("HERVK-int", "LTR/ERVK", 9472), ("HERVH-int", "LTR/ERV1", 6200), ("HERVW-int", "LTR/ERV1", 7000), ("HERVFRD-int", "LTR/ERV1", 7000),
        ("HERV9-int", "LTR/ERV1", 7800), ("LTR7", "LTR/ERV1", 450), ("LTR5_Hs", "LTR/ERVK", 968), ("MER41B", "LTR/ERV1", 1100), ("MER21C", "LTR/ERV1", 1400),
        ("THE1B", "LTR/ERVL-MaLR", 360), ("MSTA", "LTR/ERVL-MaLR", 380), ("MLT1A0", "LTR/ERVL-MaLR", 400), ("MLT1J-int", "LTR/ERVL-MaLR", 1500),
        ("Tigger1", "DNA/TcMar-Tigger", 2400), ("Charlie1", "DNA/hAT-Charlie", 2800), ("MER2", "DNA/TcMar-Tigger", 1000), ("Zaphod", "DNA/hAT-Blackjack", 2900),
        ("Looper", "DNA/hAT-Charlie", 2800), ("PGBD5-element", "DNA/PiggyBac", 1600), ("MER20", "DNA/hAT", 1000), ("Kanga1", "DNA/TcMar-Tc2", 2400)]
    library = []
    for label, family, size in table:
        genes = ()
        if family == "LINE/L1" and size > 5000:
            genes = (("ORF1", 908, 1925, "gene"), ("ORF2", 1987, 5812, "gene"))
        elif family == "LTR/ERVK" and size > 9000:
            genes = (("LTR5", 1, 968, "LTR"), ("gag", 1100, 2900, "gene"), ("pro", 2900, 3800, "gene"), ("pol", 3800, 6900, "gene"), ("env", 7000, 8400, "gene"), ("LTR5 ", 8505, 9472, "LTR"))
        elif family == "LTR/ERV1" and size > 6000:
            genes = (("gag", 900, 2400, "gene"), ("pol", 2300, 5000, "gene"), ("env", 5000, size - 700, "gene"))
        elif family.startswith("DNA/") and size > 1500:
            genes = (("transposase", 200, size - 200, "gene"),)
        library.append(Donor(label if len(label) > 9 else f"{label} ({family})", size, False, genes, f"{label}#{family}", (), kind="transposon", info=(("Family", family),)))
    return library


TRANSPOSONS = transposon_library()
TRANSPOSON_POPULARITY = [10, 8, 6, 5, 3, 2, 1.5, 3, 2, 1.5, 4, 3, 2, 2, 1.5, 1, 1.5, 2, 1, 2, 1.5, 1, 1, 1, 1, 1.2, 1, 1, 1, 1, 1, 1, 1.2, 1, 0.6, 0.6, 0.6, 0.5, 0.5, 0.4]


@dataclass
class Place:
    """One made-up insertion: where it sits in the recipient, and which donor bases touch it on each side."""
    chrom: str
    left: int  # last recipient base before the donor DNA
    right: int  # first recipient base after it
    forward: bool
    ends: dict  # flank: donor base at that join
    blind: bool = False  # the donor side of the reads cannot be placed, so the join shows only as a cut
    overlap: dict = field(default_factory=dict)  # flank: bases that could belong to either side
    donor: object = None  # the virus (or element) that this insertion is of

    def step(self, flank):
        """Which way along the donor one moves when going away from the join, into the donor DNA."""
        return 1 if (flank == "L") == self.forward else -1


# ---------- Places ----------

def spot(rng, genes, name=None, near=None):
    """A position in the recipient: inside a gene (mostly in an intron, now and then in an exon) or between genes. `near` is
    (chromosome, base) of an earlier place in the same gene, which the new one is put close to. Without genes, anywhere."""
    if genes is None:
        chrom = rng.choices([each[0] for each in CHROMOSOMES[:23]], [each[1] for each in CHROMOSOMES[:23]])[0]
        return {"chrom": chrom, "at": rng.randint(1_000_000, dict(CHROMOSOMES)[chrom] - 1_000_000)}
    if name or rng.random() < 0.78:
        chrom, (start, end, _, _, exons) = next(each for each in genes.rows if each[1][2] == name) if name else rng.choice(genes.rows)
        if near:
            at = min(max(near[1] + rng.choice((-1, 1)) * rng.randint(2500, 21_000), start + 300), end - 300)
        elif rng.random() < 0.1:
            at = rng.randint(*rng.choice(exons))
        else:
            gaps = [(before[1] + 1, after[0] - 1) for before, after in zip(exons, exons[1:])]
            low, high = rng.choices(gaps, [max(1, last - first) for first, last in gaps])[0]
            edge = min(300, (high - low) // 3)
            at = rng.randint(low + edge, high - edge)
        return {"chrom": chrom, "at": at}
    while True:  # between genes
        chrom, (start, end, *_) = rng.choice(genes.rows)
        away = round(min(120_000, max(3500, rng.lognormvariate(10.2, 0.9))))
        at = start - away if rng.random() < 0.5 else end + away
        if 1_000_000 < at < dict(CHROMOSOMES)[chrom] - 1_000_000 and not genes.overlapping(chrom, at - 800, at + 800):
            return {"chrom": chrom, "at": at}


def make_place(rng, donor, genes, taken, name=None, near=None):
    """An insertion at a random spot, away from those `taken`. `near` is (chromosome, base) to put it close to."""
    while True:
        found = spot(rng, genes, name, near)
        if all(chrom != found["chrom"] or abs(at - found["at"]) > 2200 for chrom, at in taken):
            break  # closer than this, the engine would see one place
    taken.append((found["chrom"], found["at"]))
    at, forward = found["at"], rng.random() < 0.5
    ends = {"L": rng.randint(1, donor.length), "R": rng.randint(1, donor.length)}
    if donor.ends:
        first, last = donor.ends if forward else donor.ends[::-1]
        whole = rng.random() < 0.72  # most insertions reach the ends of the virus, the rest have lost a part of it
        ends = {"L": first if whole or rng.random() < 0.4 else ends["L"], "R": last if whole or rng.random() < 0.4 else ends["R"]}
    gap = -4 if donor.ends else rng.choice((1, 1, 1, 8, 23))  # HIV's own enzyme repeats five bases on both sides
    return Place(found["chrom"], at, at + gap, forward, ends, blind=rng.random() < 0.09,
                 overlap={"L": rng.choice((0, 0, 1, 2, 3)), "R": rng.choice((0, 0, 1, 2, 4))}, donor=donor)


# ---------- Read pairs ----------

def stretches(donor, place, flank, first, last):
    """The donor bases of offsets first..last from a join as (start, end), keeping the longest unbroken stretch."""
    bases = [donor.at(place.ends[flank], place.step(flank), offset) for offset in range(first, last + 1)]
    runs, run = [], [bases[0]]
    for base in bases[1:]:
        if abs(base - run[-1]) == 1:
            run.append(base)
        else:
            runs.append(run)
            run = [base]
    best = max([*runs, run], key=len)
    return min(best), max(best), len(best)


def make_pair(rng, donor, place, flank, want):
    """A read pair around one join, as the engine keeps it, of the sort asked for: "split", "across" or "other"."""
    if want == "other":  # both mates on the recipient, with a short match to the donor inside one of them
        start = (place.left if flank == "L" else place.right) + rng.randint(-330, 120)
        low = rng.randint(1, donor.length - 60)
        sizes = rng.randint(30, 55), rng.randint(180, 420)
        return {"kind": 1, "split": False, "cut": None, "unique": rng.random() < 0.7, "recipient": [
            [start, start + READ - 1, 0, 0, "+"], [start + sizes[1] - READ, start + sizes[1] - 1, 0, 0, "-"]],
            "donor": [[low, low + sizes[0], 60, READ - 61 - sizes[0], "+"]]}
    while True:
        size = max(READ + 10, min(760, round(rng.gauss(430, 90))))
        begin = rng.randint(-size + 1, -1)  # the join lies between -1 and 0
        mates = [(begin, begin + READ - 1), (begin + size - READ, begin + size - 1)]
        recipient, on_donor, split, cut = [], [], False, None
        status = {"recipient": [], "donor": []}
        for number, (first, last) in enumerate(mates):
            before, after = max(0, min(last, -1) - first + 1), max(0, last - max(first, 0) + 1)
            mine, other = (before, after) if flank == "L" else (after, before)
            strand = "+-"[number]
            seen = other >= SHORTEST and not (place.blind and other < READ)
            if mine >= SHORTEST:
                if flank == "L":
                    part = [place.left + first + 1, place.left + min(last, -1) + 1, 0, other]
                else:
                    part = [place.right + max(first, 0), place.right + last, other, 0]
                recipient.append([*part, strand])
                if other >= CALLING.min_clip:
                    cut = place.left if flank == "L" else place.right
            if seen:
                near, far = (max(first, 0), last) if flank == "L" else (-1 - min(last, -1), -1 - first)
                low, high, length = stretches(donor, place, flank, near, far)
                clip = READ - length
                up = place.step(flank) > 0  # the join is at the low end of the donor bases
                on_donor.append([low, high, clip if up else 0, 0 if up else clip, strand if place.forward else "+-"[strand == "+"]])
            split = split or (mine >= SHORTEST and seen)
            status["recipient"].append(mine >= 30)
            status["donor"].append(seen and other >= 30)
        found = {"recipient": sum(status["recipient"]), "donor": sum(status["donor"])}
        apart = found == {"recipient": 1, "donor": 1} and status["recipient"] != status["donor"]
        kind = 0 if apart else 1 if found == {"recipient": 2, "donor": 1} else 2 if found == {"recipient": 1, "donor": 2} else 3
        if want == "split":  # where the donor side cannot be placed, a read that is cut short at the join is all there is
            right = kind == 0 and cut is not None if place.blind else split
        else:
            right = kind == 0 and not split
        if recipient and on_donor and right:
            return {"kind": kind, "split": split, "cut": cut, "unique": True, "recipient": recipient, "donor": on_donor}


PLANS = {  # per tier: split reads left and right, pairs across, other pairs, as (least, most)
    1: ((5, 30), (0, 24), (2, 26), (0, 9)), 2: ((1, 4), (0, 2), (0, 6), (0, 4)),
    3: ((0, 2), (0, 0), (0, 2), (1, 3)), 4: ((0, 1), (0, 0), (0, 1), (1, 3)),
}


def make_pairs(rng, donor, place, tier, share=1.0):
    """The read pairs of one sample at one place, for evidence of about the tier asked for."""
    plan = [rng.randint(low, high) if high <= 6 else round(low + (high - low) * rng.random() ** 2.2) for low, high in PLANS[tier]]
    if tier > 1 and not plan[0] + plan[1] + plan[2]:
        plan[rng.choice((0, 2))] = 1
    wanted = [("L", "split", plan[0]), ("R", "split", plan[1]), ("L", "across", plan[2] - plan[2] // 2),
              ("R", "across", plan[2] // 2), ("L", "other", plan[3])]
    if rng.random() < 0.5:  # as often seen from the other side
        wanted = [({"L": "R", "R": "L"}[flank], want, count) for flank, want, count in wanted]
    pairs = [make_pair(rng, donor, place, flank, want) for flank, want, count in wanted for _ in range(max(count > 0, round(count * share)))]
    while len(pairs) < CALLING.min_fragments or sum(len(each["recipient"]) for each in pairs) < CALLING.min_reads:
        pairs.append(make_pair(rng, donor, place, "L", "other"))
    return pairs


# ---------- Loci, counted from the read pairs ----------

def joins_of(donor, place, pairs):
    """The joins that the pairs of one sample show, best supported first. Their genes are named later, as the engine names them."""
    found = []
    for flank, base in (("L", place.left), ("R", place.right)):
        cut = [number for number, each in enumerate(pairs) if each["cut"] == base]
        split = [number for number in cut if pairs[number]["split"]]
        if not split and len(cut) < CALLING.min_clip_fragments:
            continue
        found.append({
            "recipient": base, "flank": flank, "orientation": ("+" if place.forward else "-") if split else None,
            "donor_chrom": donor.contig if split else None, "donor": place.ends[flank] if split else None,
            "reads": len(split or cut), "microhomology": place.overlap[flank] if split else None, "split": len(split),
            "clipped": len(cut), "fragments": len(cut)})
    return sorted(found, key=lambda each: (-each["fragments"], each["recipient"]))


def make_locus(rng, donor, place, sample, pairs, copies=0):
    """One place in one sample. `copies` are read pairs that repeat a molecule already counted."""
    points = joins_of(donor, place, pairs)
    spans = [part for each in pairs for part in each["recipient"]]
    bases = sorted(base for each in pairs for part in each["donor"] for base in part[:2])
    kinds = Counter(KINDS[each["kind"]] for each in pairs if each["kind"] < 3)
    split = sum(each["split"] for each in pairs)
    discordant = sum(each["kind"] == 0 and not each["split"] for each in pairs)
    shared = sum(each["kind"] in (1, 2) and not each["split"] and each["unique"] for each in pairs)
    return {
        "chr": place.chrom, "start": min(part[0] for part in spans), "stop": max(part[1] for part in spans),
        "reads": len(spans) + 2 * copies, "pairs": len(pairs) + copies, "fragments": len(pairs),
        "types": sorted(set(kinds) | ({"split"} if split else set())), "kinds": dict(kinds), "split": split,
        "discordant": discordant, "shared": shared, "unique": sum(each["unique"] for each in pairs), "breakpoints": points,
        "viruses": {donor.contig: len(pairs)}, "donor": [bases[0], bases[-1]], "score": 2 * split + discordant + 0.5 * shared,
        "confidence": confidence(points[0]["fragments"] if points else 0, discordant, split, CALLING),
        "detail": [[each["kind"], f"{sample}.{rng.randint(1, 400_000_000)}", each["recipient"], each["donor"],
                    each["split"] + 2 * each["unique"]] for each in sorted(pairs, key=lambda each: not each["split"])],
        "sample": sample}


def probe_tier(members, donor, total):
    """The tier that the engine gives to the loci of one place, or 0 if the engine does not see an insertion there."""
    loci = [{**each, "key": f"{each['sample']}:probe"} for each in members]
    found = merge_samples(loci, CALLING)
    return rank_transfers(found, loci, CALLING, total, donor.name)[0]["tier"] if len(found) == 1 else 0


# ---------- Samples ----------

def depth_along(rng, donor, pairs, size=100):
    """Mean depth of the donor's reads in steps of `size` bases: even, but for the ends and a stretch that some copies lost."""
    mean, bins = pairs * 2 * READ * 0.96 / donor.length, math.ceil(donor.length / size)
    middle, wide, lost = rng.uniform(0.35, 0.7), rng.uniform(0.08, 0.2), rng.uniform(0.2, 0.75) if donor.ends else 0.1
    waves = [(rng.uniform(0.03, 0.16), rng.uniform(1, 14), rng.uniform(0, 6)) for _ in range(5)]
    shape = [max(0.02, (1 - lost * math.exp(-(((at / bins) - middle) / wide) ** 2) + sum(high * math.sin(often * at / bins * 6.28 + by) for high, often, by in waves))
                 * min(1, 0.35 + min(at, bins - 1 - at) / 5)) for at in range(bins)]
    scale = mean / (sum(shape) / bins)
    return {"bin": size, "mean": [round(max(0.0, rng.gauss(each * scale, math.sqrt(each * scale) * 0.35)), 2) for each in shape]}


def depth_by_profile(rng, donors, per_million, sequenced, floor, size=100, keep=25):
    """The depth of a sample along a library of donors, as the engine writes it for a screen: only the donors with reads are listed, and
    only the `keep` busiest carry their depth. `per_million` is {donor: reads per million pairs}; `floor` the reads that insertions need."""
    reads = {each.contig: max(round(per_million.get(each.contig, 0) * sequenced / 1e6), floor.get(each.contig, 0)) for each in donors}
    busiest = set(sorted((name for name, count in reads.items() if count), key=lambda name: -reads[name])[:keep])
    contigs, joined = [], []
    for donor in donors:
        count = reads[donor.contig]
        if not count:
            continue
        means = depth_along(rng, donor, max(1, count // 2), size)["mean"] if donor.contig in busiest else []
        contigs.append({"name": donor.contig, "length": donor.length, "reads": count, "mean": means})
        joined += means
    return {"bin": size, "mean": joined, "contigs": contigs}


def depth_of(rng, donors, shares, total, size=100):
    """The depth of a sample along every donor sequence, as the engine writes it: {bin, mean (all of them one after the other), contigs}."""
    contigs, joined = [], []
    for donor, share in zip(donors, shares):
        pairs = round(total * share)
        means = depth_along(rng, donor, max(pairs, 1), size)["mean"] if pairs else [0.0] * math.ceil(donor.length / size)
        contigs.append({"name": donor.contig, "length": donor.length, "reads": round(pairs * 2 * 0.96), "mean": means})
        joined += means
    return {"bin": size, "mean": joined, "contigs": contigs}


def quality_curves(rng, poor=0.0):
    curves = []
    for mate in (1, 2):
        for trimmed in (False, True):
            drop = (0.018 + 0.012 * mate + poor) * (0.7 if trimmed else 1)
            curves.append({"mate": mate, "trimmed": trimmed, "points": [
                [base, round(min(37.0, 31.5 + base) if base < 6 else 36.8 - drop * max(0, base - 25) ** (1.1 + poor * 2) / 1.6 + rng.uniform(-0.15, 0.15), 1)]
                for base in range(1, READ + 1)]})
    return curves


def make_sample(rng, name, donor, wgs, oddity=""):
    """The figures of one sample before its insertions are known. `oddity` makes one figure stand out."""
    sequenced = round(max(9e7, rng.gauss(3.9e8, 7e7))) if wgs else round(rng.uniform(4e6, 9e6))
    per_million = min(60, rng.lognormvariate(0.3, 1.3)) if wgs else rng.lognormvariate(4.8, 0.7)
    if oddity == "viral":
        per_million = 2100.0
    # the noise: crossing fragments that landed alone. A culture full of unintegrated virus has tens of thousands, and then a
    # place needs more fragments before chance can be ruled out
    alone = rng.randint(30_000, 90_000) if oddity == "noisy" else round(rng.lognormvariate(3.8 if wgs else 2.4, 0.9))
    return {
        "name": name, "accession": name if name.startswith("SRR") else "", "alone": alone,
        "input_gb": round(sequenced * 2 * READ * 0.53 / 1e9, 1), "sequenced": sequenced, "trimmed": round(sequenced * rng.uniform(0.962, 0.991)),
        "donor_pairs": round(sequenced * per_million / 1e6), "quality": quality_curves(rng, 0.03 if oddity == "quality" else 0),
        "insert_peak": 188 if oddity == "insert" else round(rng.gauss(352, 21)), "duplication": 0.462 if oddity == "copies" else round(rng.uniform(0.06, 0.16), 4),
        "gc": round(rng.gauss(0.411, 0.006), 4), "q30": 0.741 if oddity == "quality" else round(rng.uniform(0.905, 0.953), 4),
        "adapter_trimmed": round(sequenced * rng.uniform(0.01, 0.05)),
    }


def result_of(rng, sample, donors, popularity, mine, profile=None):
    """What the engine keeps of one finished sample: its loci, its read figures and the depth along every donor sequence. With a
    `profile` ({donor: reads per million pairs} of this sample) the reads of each donor are as it says."""
    crossing = sum(sum(each["kinds"].values()) for each in mine)
    donor_pairs = max(sample["donor_pairs"], round(crossing * 1.4) + 3)
    shares = [1.0]
    if len(donors) > 1 and profile is None:  # each sample has its own mix of the viruses
        mixed = [weight * rng.lognormvariate(0, 0.8) for weight in popularity]
        shares = [each / sum(mixed) for each in mixed]
    floor = {}
    for each in mine:
        for name, count in each.get("viruses", {}).items():
            floor[name] = floor.get(name, 0) + count * 3
    if profile is not None:
        depth = depth_by_profile(rng, donors, profile, sample["sequenced"], floor)
        donor_pairs = max(donor_pairs, sum(each["reads"] for each in depth["contigs"]) // 2 + round(crossing * 1.4) + 3)
    else:
        depth = depth_of(rng, donors, shares, donor_pairs)
        for each in depth["contigs"]:  # a sample cannot have fewer reads of a donor than the fragments of it that its places hold (the engine checks this: rank.donor_control)
            each["reads"] = max(each["reads"], floor.get(each["name"], 0))
    return {
        "loci": mine, "donor_pairs": donor_pairs, "totals": {"crossing": crossing, "split": sum(each["split"] for each in mine), "alone": sample["alone"]},
        "quality": {key: sample[key] for key in ("sequenced", "trimmed", "quality", "insert_peak", "duplication", "gc", "q30", "adapter_trimmed")},
        "profile": sample.get("profile"), "accession": sample["accession"], "input_gb": sample["input_gb"],
        "donor_depth": depth}


# ---------- The run ----------

def schedule(rng, samples, threads=32, wgs=True, donor_name=""):
    """Jobs as the engine would run them: downloads ahead of the scans, two scans at a time, then the short steps."""
    jobs = [{"job": f"index {donor_name}" if donor_name else "index HIV-1" if wgs else "index hpv16", "sample": "", "threads": 1, "start": 0.4, "end": 1.6},
            {"job": "index hg38", "sample": "", "threads": 1, "start": 1.6, "end": 3130.0 if wgs else 41.0}]
    ready, lanes, lines, waiting = jobs[1]["end"], [2.0, 2.0], [2.0, 2.0], []
    for sample in samples:
        line = min(range(2), key=lanes.__getitem__)
        begin = lines[0] if len(waiting) < 5 else max(lines[0], waiting[-5])  # no more than a few samples' reads on disk at once
        if sample["accession"]:
            took = sample["input_gb"] * 1000 / rng.uniform(70, 125)
            jobs.append({"job": "download", "sample": sample["name"], "threads": 0, "start": begin, "end": begin + took, "gb": sample["input_gb"]})
            lines = sorted([begin + took, lines[1]])
            begin += took
            unpacking = sample["input_gb"] * rng.uniform(1.5, 3)
            jobs.append({"job": "unpack", "sample": sample["name"], "threads": 2, "start": begin, "end": begin + unpacking, "gb": sample["input_gb"]})
            begin += unpacking
        start = max(begin, lanes[line])
        lanes[line] = start + sample["sequenced"] / (rng.uniform(2.6e5, 3.3e5) if wgs else 1.6e5)
        jobs.append({"job": "scan", "sample": sample["name"], "threads": threads // 2, "start": start, "end": lanes[line]})
        waiting.append(start)
        begin = max(lanes[line], ready) + rng.uniform(0.1, 1)
        for job, count, took in (("recipient", 8, rng.uniform(35, 90) if wgs else rng.uniform(5, 9)), ("evidence", 1, rng.uniform(2, 14))):
            jobs.append({"job": job, "sample": sample["name"], "threads": count, "start": begin, "end": begin + took})
            begin += took + 0.2
        sample["since"] = round(begin, 1)
        last = jobs[-3]["end"] - jobs[-3]["start"]
        sample["profile"] = {"scan": [
            {"name": tool, "code": 0, "seconds": round(last, 1), "cpu_seconds": round(last * busy, 1), "memory_mb": memory}
            for tool, busy, memory in (("fastp", 4.6, 1610.4), ("bwa-mem2", 9.3, 2288.1), ("samtools", 0.7, 41.5))],
            "recipient": [{"name": tool, "code": 0, "seconds": round(jobs[-2]["end"] - jobs[-2]["start"], 1), "cpu_seconds": cpu, "memory_mb": memory}
                          for tool, cpu, memory in (("samtools", 1.3, 22.0), ("bwa", 74.9, 5630.2), ("samtools", 0.6, 19.4))]}
    return [{**job, "start": round(job["start"], 2), "end": round(job["end"], 2)} for job in jobs]


def reading_at(rng, jobs, moment, threads=32):
    busy = sum(job["threads"] for job in jobs if job["start"] <= moment < job["end"])
    fetching = sum(job["job"] == "download" for job in jobs if job["start"] <= moment < job["end"])
    cpu = min(99.6, max(0.4, busy / threads * 93 + fetching * 1.5 + rng.gauss(0, 2.4)))
    scans = sum(job["job"] == "scan" for job in jobs if job["start"] <= moment < job["end"])
    return {"t": round(moment, 1), "cpu": round(cpu, 1), "cores": [min(100, max(0, round(rng.gauss(cpu, 7 + (cpu < 90) * 15)))) for _ in range(threads)],
            "memory_gb": round(3.2 + 4.1 * scans + 6 * (busy % 16 >= 8) + rng.uniform(-0.3, 0.3), 2), "read_mb_s": round(scans * rng.uniform(55, 95), 1),
            "write_mb_s": round(fetching * rng.uniform(70, 125) + rng.uniform(0, 9), 1), "host_cpu": round(min(100, cpu + rng.uniform(0, 3)), 1),
            "host_memory_gb": round(19 + 4.1 * scans + rng.uniform(-0.4, 0.4), 1), "gpu": round(abs(rng.gauss(1.5, 1.4)), 1), "gpu_memory_gb": 1.9,
            "gpu_watts": rng.randint(21, 34)}


def usage_of(series, seconds):
    cpu = sorted(each["cpu"] for each in series)
    return {"seconds": round(seconds, 1), "cpu_mean": round(sum(cpu) / len(cpu), 1), "cpu_p95": cpu[int(0.95 * (len(cpu) - 1))],
            "cpu_over_90_share": round(sum(each > 90 for each in cpu) / len(cpu), 2), "memory_peak_gb": max(each["memory_gb"] for each in series),
            "read_mb_peak": max(each["read_mb_s"] for each in series), "write_mb_peak": max(each["write_mb_s"] for each in series),
            "gpu_mean": round(sum(each["gpu"] for each in series) / len(series), 1), "gpu_peak": max(each["gpu"] for each in series),
            "gpu_memory_peak_gb": 1.9, "gpu_watts_mean": 26.4}


# ---------- The document ----------

STAGE_OF = {"download": "reading", "unpack": "reading", "scan": "scanning", "recipient": "aligning", "evidence": "evidence"}
LAST_JOB = {"download": "download", "unpack": "unpack", "scan": "scan", "recipient": "recipient", "evidence": "evidence"}


def make_document(rng, donor, samples, wanted, dataset, genes=CROWD, often=(), shared=(), library="dna", warnings=(), wgs=True, uncounted=0,
                  annotated=True, hot=OFTEN, recipient="hg38", until=None, failed=None, noisy=(), popularity=None, group="viruses", bases=False, profile=None):
    """A whole document, which the engine's own `assemble` makes from made-up loci. `wanted` is how many insertions of each
    tier, `often` how many samples hit each of the genes `hot` in different places, `shared` how many samples show the same
    place. `failed` is {sample: message} for samples that failed (a key that is no sample belongs to the run). With `until`, a
    share of the run's time, the run is cut there: samples that are not finished have no results, and the status that the
    engine would be writing at that moment comes back with the document. `donor` is one Donor or a list of them (several viruses, or a
    library of transposons) with their `popularity`: how often each is the one that a place holds."""
    donors = [donor] if isinstance(donor, Donor) else list(donor)
    popularity = popularity or [1] * len(donors)
    database = FakeGenes(genes) if annotated else None
    failed = failed or {}
    places, taken, names = [], [], [each["name"] for each in samples]
    weights = [rng.lognormvariate(0, 0.9) * (6 if name in noisy else 1) for name in names]  # a few samples have many insertions, some none
    pick = (lambda: donors[0]) if len(donors) == 1 else (lambda: rng.choices(donors, popularity)[0])
    for name, count in zip(hot, often):
        first = make_place(rng, pick(), database, taken, name)
        for number, sample in enumerate(rng.sample(names, count)):
            place = make_place(rng, pick(), database, taken, name, near=(first.chrom, first.left)) if number else first
            places.append((place, [sample], min(4, 1 + number // 2 + rng.randint(0, 1))))
    for count in shared:
        begin = rng.randrange(max(1, len(names) - count))  # neighbours in the list, as sister samples are
        places.append((make_place(rng, pick(), database, taken), names[begin:begin + count], rng.choice((1, 1, 2, 3))))
    for tier, count in wanted.items():
        places += [(make_place(rng, pick(), database, taken), rng.choices(names, weights), tier) for _ in range(count - sum(each[2] == tier for each in places))]

    loci = []
    for place, there, tier in places:
        place.blind = place.blind and tier > 1  # an insertion cannot be confirmed without its exact join
        for _ in range(50):  # until chance has given the evidence that this tier asks for, or nearly
            members = [make_locus(rng, place.donor, place, sample, make_pairs(rng, place.donor, place, tier, 1 if not number else rng.uniform(0.15, 0.8)))
                       for number, sample in enumerate(there)]
            if probe_tier(members, place.donor, len(samples)) == tier:
                break
        if rng.random() < 0.08 and tier < 4:
            members[0].update(reads=members[0]["reads"] + 8 * members[0]["fragments"], pairs=members[0]["pairs"] * 5)
        loci += members
    for _ in range(uncounted):  # places whose reads fit elsewhere too, which are listed but not counted
        place, sample = make_place(rng, pick(), database, taken), rng.choice(names)
        loci.append(make_locus(rng, place.donor, place, sample, [make_pair(rng, place.donor, place, "L", "other") for _ in range(rng.randint(3, 14))]))
    for name in names:  # a locus is numbered within its sample, strongest first, as the engine does
        for number, each in enumerate(sorted((one for one in loci if one["sample"] == name), key=lambda one: (-one["score"], -one["reads"], one["chr"], one["start"])), 1):
            each["id"] = number

    jobs = schedule(rng, samples, wgs=wgs, donor_name=group if len(donors) > 1 else "")
    seconds = max(job["end"] for job in jobs)
    now = seconds * until if until else None
    stop = now if now is not None else seconds
    for name, message in failed.items():  # a sample that failed has the jobs that ran before its failure and no results
        mine = [job for job in jobs if job["sample"] == name]
        if mine:
            stopped = next((job for job in mine if job["job"] in message.split(":")[0]), mine[-1])
            jobs = [job for job in jobs if job["sample"] != name or job["start"] <= stopped["start"]]
            for job in jobs:
                if job["sample"] == name and job["job"] == stopped["job"]:
                    job["end"] = round(job["start"] + (job["end"] - job["start"]) * 0.7, 2)
    series = [reading_at(rng, jobs, stop * at / 600) for at in range(1, 600)] if stop > 600 else [reading_at(rng, jobs, moment) for moment in range(1, round(stop))]
    status, results, waiting = {}, {}, 0
    for sample in samples:
        name = sample["name"]
        mine = [job for job in jobs if job["sample"] == name]
        started = [job for job in mine if now is None or job["start"] <= now]
        if name in failed:
            status[name] = {"stage": "failed", "since": mine[-1]["end"] if mine else 0.0, "message": failed[name][-400:]}
        elif now is None or (started and len(started) == len(mine) and started[-1]["end"] <= now):
            status[name] = {"stage": "done", "since": sample["since"] if now is None else started[-1]["end"]}
            results[name] = result_of(rng, sample, donors, popularity, profile=profile(name) if profile else None, mine=sorted((one for one in loci if one["sample"] == name), key=lambda one: one["id"]))
        elif started:
            status[name] = {"stage": STAGE_OF[started[-1]["job"]], "since": started[-1]["start"]}
            if started[-1]["job"] in ("download", "unpack"):
                status[name]["note"] = f"{sample['input_gb']:.1f} GB"
        else:
            waiting += 1
            status[name] = {"stage": "waiting", "note": "waiting for disk" if waiting <= 4 else "waiting for its turn"}
    if now is not None:
        jobs = [{**job, "end": min(job["end"], round(now, 2))} for job in jobs if job["start"] <= now]
        series = [each for each in series if each["t"] <= now]
        done = [name for name, each in status.items() if each["stage"] == "done"]
        for name in done[:2]:
            status[name]["reused"] = True

    found = Findings(
        dataset=dataset, samples=names, results=results, donor_name=group if len(donors) > 1 else donors[0].name, donor_length=sum(each.length for each in donors),
        donor_genes=[gene for each in donors for gene in each.track()],
        contigs=[contig_of(each) for each in donors], donor_library=library_of(donors) if bases else [],
        recipient_name=recipient, chromosomes=[tuple(each) for each in CHROMOSOMES], calling=CALLING, status=status, failures=dict(failed),
        genes=database, settings={"threads": 32, "memory_gb": 30.1, "aligner": "bwa-mem2", "scan_threads": 16, "samples_in_flight": 2,
                                  "downloads": 2, "disk_gb": 100},
        jobs=jobs, series=series, usage=usage_of(series, stop), versions={"fastp": "1.4.0", "bwa-mem2": "2.2.1", "bwa": "0.7.19-r1273", "samtools": "1.24", "python": "3.14.11"},
        machine={"cpus": 32, "memory_gb": 33.5, "gpu": "NVIDIA GeForce RTX 5080", "system": "a made-up machine"}, library=library,
        warnings=list(warnings), circular=any(each.circular for each in donors))
    document = assemble(found)
    document["meta"].update(generated="2026-12-22T21:14:05+11:00", fixture=True)
    if now is None:
        return document
    live = {"time": 1797934445.0, "dataset": dataset, "threads": 32, "busy": sum(job["threads"] for job in jobs if job["start"] <= now < job["end"] + 1e-9),
            "started": 1797934445.0 - now, "samples": status, "telemetry": [reading_at(rng, jobs, now - 120 + second) for second in range(1, 121)]}
    return document, live


# ---------- The scenes ----------

def accessions(count, first=99_000_001):
    return [f"SRR{first + number}" for number in range(count)]  # far beyond the last run that the archive has given out


def scene_single(rng):
    return make_document(rng, HPV16, [make_sample(rng, "SRR99000001", HPV16, False)], {1: 2, 2: 2, 3: 4, 4: 4}, "single", wgs=False, uncounted=3, bases=True)


def scene_trio(rng):
    samples = [make_sample(rng, name, HPV16, False, "noisy" if name == "tumour_B" else "") for name in ("tumour_A", "tumour_B", "normal")]
    return make_document(rng, HPV16, samples, {1: 3, 2: 4, 3: 6, 4: 9}, "trio", shared=(2, 3), wgs=False, uncounted=5, noisy=("tumour_B",))


def scene_cohort(rng, wanted=None, shared=(5, 3, 2, 2), uncounted=60, dataset="hiv-wgs-cohort", **more):
    odd = {6: "viral", 9: "noisy", 13: "quality", 21: "copies", 26: "insert"}
    samples = [make_sample(rng, name, HIV, True, odd.get(number, "")) for number, name in enumerate(accessions(30))]
    warnings = ["The gene file has no chromosome chrUn_KI270742v1, so the genes there are not named. Check that the genome and the gene file "
                "name their chromosomes alike."]
    return make_document(rng, HIV, samples, wanted or {1: 9, 2: 22, 3: 46, 4: 75}, dataset, often=(6, 4, 3), shared=shared, warnings=warnings,
                         uncounted=uncounted, noisy=[samples[number]["name"] for number, kind in odd.items() if kind == "noisy"], **{"bases": True, **more})


def scene_multivirus(rng):
    """The same cohort looked at for six viruses of very different sizes at once: HBV is the commonest, EBV is 172 kb long."""
    odd = {4: "viral", 9: "noisy", 13: "quality", 21: "copies", 26: "insert"}
    samples = [make_sample(rng, name, HIV, True, odd.get(number, "")) for number, name in enumerate(accessions(30))]
    warnings = ["The gene file has no chromosome chrUn_KI270742v1, so the genes there are not named. Check that the genome and the gene file "
                "name their chromosomes alike."]
    return make_document(rng, VIRUSES, samples, {1: 10, 2: 24, 3: 40, 4: 60}, "multivirus-cohort", often=(6, 4, 3), shared=(5, 3, 2, 2), warnings=warnings, uncounted=40,
                         noisy=[samples[number]["name"] for number, kind in odd.items() if kind == "noisy"], popularity=VIRUS_POPULARITY, group="viruses", bases=True)


def scene_transposons(rng):
    """A donor that holds 40 short elements, with long names: the page has to list them, search them and page through them."""
    samples = [make_sample(rng, name, HIV, True, "noisy" if number == 3 else "") for number, name in enumerate(accessions(12))]
    return make_document(rng, TRANSPOSONS, samples, {1: 8, 2: 16, 3: 24, 4: 34}, "transposons", often=(4, 3), shared=(3, 2), uncounted=24, noisy=[samples[3]["name"]],
                         popularity=TRANSPOSON_POPULARITY, group="transposons", bases=True)


def plain_genes(seed, length, count, prefix):
    """Genes spread along a sequence, for the donors whose real annotation is not worth copying here."""
    rng = random.Random(seed)
    step, found = max(1, (length - 600) // count), []
    for number in range(count):
        start = 300 + number * step + rng.randint(0, step // 5)
        found.append((f"{prefix}{number + 1}", start, min(length - 100, start + int(step * rng.uniform(0.5, 0.95))), "gene"))
    return tuple(found)


def screen_transposons():
    """100 transposon elements that humans do not carry, in 20 families of 5 variants, less two that are tools known to work in human cells."""
    families = [("Tc1", "DNA/TcMar-Tc1", 1600), ("Mos1", "DNA/TcMar-Mariner", 1286), ("Hermes", "DNA/hAT", 2749), ("Hobo", "DNA/hAT", 3016), ("P-element", "DNA/P", 2907),
                ("Minos", "DNA/TcMar", 1775), ("Ac", "DNA/hAT", 4565), ("Mutator", "DNA/MULE", 4900), ("Helitron", "DNA/Helitron", 5500), ("Copia", "LTR/Copia", 5143),
                ("Gypsy", "LTR/Gypsy", 7469), ("Ty1", "LTR/Copia", 5918), ("Ty3", "LTR/Gypsy", 5351), ("BEL", "LTR/Pao", 6500), ("Jockey", "LINE/Jockey", 5400),
                ("R2", "LINE/R2", 3600), ("I-element", "LINE/I", 5400), ("Tn5", "Bacterial/IS4", 2600), ("Tn10", "Bacterial/IS10", 9300), ("IS1", "Bacterial/IS1", 768)]
    rng, found = random.Random("screen transposons"), []
    for number in range(98):
        base, family, size = families[number % len(families)]
        variant, length = number // len(families) + 1, round(size * rng.uniform(0.92, 1.06))
        genes = (("transposase", 150, length - 150, "gene"),) if family.startswith(("DNA", "Bacterial")) else (("gag", 400, 1800, "gene"), ("pol", 1750, length - 700, "gene")) if length > 4000 else (("ORF1", 200, 1100, "gene"), ("ORF2", 1150, length - 100, "gene"))
        found.append(Donor(f"{base}-{variant}", length, False, genes, f"{base}-{variant}#{family}", (), kind="transposon", info=(("Family", family), ("Found in", "insects, fungi and bacteria; not in humans"))))
    found.append(Donor("piggyBac", 2475, False, (("transposase", 120, 2150, "gene"),), "piggyBac#DNA/PiggyBac", (), kind="transposon",
                       info=(("Family", "DNA/PiggyBac"), ("Tool known to work in human cells", "yes: used to put genes into human cells"), ("Human homology", "low: the human genome holds only distant relatives"))))
    found.append(Donor("Sleeping Beauty", 1639, False, (("SB transposase", 160, 1250, "gene"),), "SleepingBeauty#DNA/TcMar-Tc1", (), kind="transposon",
                       info=(("Family", "DNA/TcMar-Tc1"), ("Tool known to work in human cells", "yes: used to put genes into human cells"), ("Human homology", "moderate: Tc1-like elements lie in the human genome"))))
    return found


def screen_donors():
    """13 viruses and 100 transposon elements, as a screen of everything that could have joined a human genome."""
    viruses = [HBV, HPV16, HPV18, HTLV1, MCPYV, EBV, HIV,
               Donor("HHV-6A", 159_378, False, plain_genes("hhv6a", 159_378, 60, "U"), "NC_001664.4", ()), Donor("HHV-6B", 162_114, False, plain_genes("hhv6b", 162_114, 60, "U"), "NC_000898.1", ()),
               Donor("KSHV", 137_969, False, plain_genes("kshv", 137_969, 50, "ORF"), "NC_009333.1", ()),
               Donor("SV40", 5243, True, (("VP2", 565, 1626, "gene"), ("VP1", 1488, 2574, "gene"), ("LT", 2691, 5159, "gene")), "NC_001669.1", (), info=(("Tool known to work in human cells", "no: but its sequence is in many vectors"),)),
               Donor("AAV2", 4679, False, (("5' ITR", 1, 145, "LTR"), ("rep", 321, 2186, "gene"), ("cap", 2203, 4410, "gene"), ("3' ITR", 4535, 4679, "LTR")), "NC_001401.2", ()),
               Donor("HAdV-5", 35_938, False, plain_genes("hadv5", 35_938, 30, "L"), "AC_000008.1", ())]
    return viruses + screen_transposons()


def scene_screen(rng):
    """Every sample against 13 viruses and 100 transposon elements: most cells are empty, HPV16 and HBV are joined, EBV and the HHV-6 viruses are
    present without being joined, and a transposon tool is in two samples as a vector."""
    donors = screen_donors()
    by = {each.name: each.contig for each in donors}
    names = accessions(30)
    samples = [make_sample(rng, name, HIV, True) for name in names]
    plan, spread = {}, random.Random("screen plan")
    for number, name in enumerate(names):
        row = plan[name] = {by["HHV-6A"]: spread.uniform(55, 95), by["HHV-6B"]: spread.uniform(50, 90)}
        if spread.random() < 0.8:
            row[by["HIV-1"]] = spread.uniform(3, 14)
        for label, where, low, high in (("HPV16", (2, 3, 4, 10, 17), 800, 9000), ("HBV", (6, 7, 22), 300, 2500), ("EBV", (1, 5, 9, 14, 19, 25), 40, 400), ("KSHV", (12,), 3, 6),
                                        ("SV40", (8, 21), 15, 30), ("piggyBac", (11, 23), 110, 190), ("Gypsy-1", (3, 15, 27), 0.6, 1.8), ("Tc1-2", (5, 9, 18, 29), 0.4, 1.0)):
            if number in where:
                row[by[label]] = spread.uniform(low, high)
    for donor in spread.sample([each for each in donors if each.kind == "transposon"], 9):  # a few more with a trace of reads in one or two samples
        for name in spread.sample(names, spread.choice((1, 1, 2))):
            plan[name].setdefault(donor.contig, spread.uniform(0.3, 1.5))
    weights = [{"HPV16": 6, "HBV": 3}.get(each.name, 0) for each in donors]
    return make_document(rng, donors, samples, {1: 4, 2: 4, 3: 6, 4: 8}, "screen-wgs", shared=(2, 2), warnings=[], uncounted=6, popularity=weights, group="donors", bases=True, profile=lambda sample: plan[sample])


def scene_large(rng):
    shared = [rng.choice((2, 2, 3, 3, 4, 5, 6, 8)) for _ in range(250)]
    return scene_cohort(rng, {1: 110, 2: 110, 3: 160, 4: 220}, shared, max(0, 1500 - 350 - sum(shared)), "large")


def scene_empty(rng):
    return make_document(rng, HIV, [make_sample(rng, name, HIV, True) for name in accessions(4)], {}, "empty", uncounted=5)


def scene_failures(rng):
    samples = [make_sample(rng, name, HIV, True) for name in accessions(8)]
    first, second = samples[2]["name"], samples[6]["name"]
    messages = {
        first: f"download of {first} stopped after 3 attempts: the archive closed the connection at 41.2 of 63.8 GB",
        second: f"scan of {second}: fastp failed with exit code 1:\nERROR: sequence and quality have different length:\n"
                f"@{second}.181223904 A00738:201:HVY5TDSXY:3:2417:9155:31406 length=150\n"
                + "ACGTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGAATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGGCG\n"
                "igzip: decompression error\n[main_mem] read 0 sequences (0 bp)...",
        "recipient index": "bwa index of hg38 was killed after 41 minutes: the kernel ran out of memory (exit code 137). Samples were "
                           "scanned, but their reads could not be aligned to the recipient until the index exists."}
    return make_document(rng, HIV, samples, {1: 3, 2: 6, 3: 9, 4: 14}, "failures", shared=(2,), failed=messages)


def scene_running(rng):
    """The cohort after two fifths of its run, with the status file that the page follows."""
    samples = [make_sample(rng, name, HIV, True) for name in accessions(30)]
    broken = samples[1]["name"]
    return make_document(rng, HIV, samples, {1: 6, 2: 12, 3: 26, 4: 40}, "running", often=(6, 4, 3), shared=(4, 2), uncounted=30, until=0.42,
                         failed={broken: f"recipient alignment of {broken}: bwa failed with exit code 137:\nKilled"})


def scene_weak(rng):
    """Nothing is confirmed or probable: the page falls back to the possible ones, and says why."""
    samples = [make_sample(rng, name, HIV, True, "noisy" if number == 2 else "") for number, name in enumerate(accessions(5))]
    return make_document(rng, HIV, samples, {3: 6, 4: 9}, "weak", uncounted=8, noisy=(samples[2]["name"],))


def scene_rna(rng):
    samples = [make_sample(rng, f"rna-{number}", HIV, False) for number in range(1, 7)]
    return make_document(rng, HIV, samples, {1: 4, 2: 7, 3: 11, 4: 17}, "rna", library="rna", shared=(3, 2), wgs=False, uncounted=8)


def scene_unannotated(rng):
    """No gene file was given: nothing is named, and the page must not say that no gene was there."""
    samples = [make_sample(rng, name, HIV, True) for name in accessions(5)]
    return make_document(rng, HIV, samples, {1: 3, 2: 5, 3: 7, 4: 8}, "unannotated", shared=(3, 2), annotated=False, uncounted=6,
                         warnings=["No gene file was given, so no insertion is named after a gene or placed in one."])


def scene_long(rng):
    """Names and lists far longer than any real run should have, to see what the page does with them."""
    donor = Donor("Human immunodeficiency virus 1 isolate HXB2 complete genome", HIV.length, False, HIV.genes, HIV.contig, HIV.ends, 98, 9084)
    names = [f"patient-{number:02d}_visit-03_CD4-memory-T-cells_flowcell-HVY5TDSXY_lane-004_replicate-{number}" for number in range(1, 7)]
    crowd = ["LINC01234", "ENSG00000285923", "AC012345.6", "RP11-1012A1.4", "MIR1302-9HG", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1-AS1", "ZNF286A-TBC1D26",
             "TVP23C-CDRT4", "PMF1-BGLAP", "ST3GAL1-DT", "TRIM39-RPP21", "NPIPB15", "GOLGA6L10", "NBPF26", "SERF1A", "SMN1", "KIAA1109", "C4B_2"]
    genes = [*GENES, *[(name, "chr6", 32_520_000 + number * 700, 32_980_000 - number * 900) for number, name in enumerate(crowd)],
             ("a-gene-with-a-name-that-goes-on-and-on-1", "chr3", 9_000_000, 9_200_000)]
    warnings = ["The gene file has no chromosome " + ", ".join(f"chrUn_KI2707{number}v1" for number in range(40, 58)) + ", so the genes there are not named. "
                "Check that the genome and the gene file name their chromosomes alike.",
                "The largest sample needs 141 GB of disk and only 100 GB was allowed for reads, so it will be fetched alone.",
                "The scratch files are kept in memory (/dev/shm): reads and indexes count against the memory the run may use."]
    return make_document(rng, donor, [make_sample(rng, name, HIV, True) for name in names], {1: 4, 2: 6, 3: 8, 4: 10},
                         "a dataset " + "with a long name " * 4, genes=genes, hot=("HLA-DRB1", "a-gene-with-a-name-that-goes-on-and-on-1"), often=(3, 2),
                         shared=(6, 4), warnings=warnings, uncounted=4, recipient="GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set")


SCENES = {name.removeprefix("scene_"): make for name, make in list(globals().items()) if name.startswith("scene_")}


def build(name, seed=1):
    """(results, status) of one scene. The status is None but for a run that is still going."""
    made = SCENES[name](random.Random(f"{name} {seed}"))
    return made if isinstance(made, tuple) else (made, None)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", type=Path, help="where to write; each scene gets a folder of its own")
    parser.add_argument("--only", default="", help="scenes to make, separated by commas; all of them if not given")
    parser.add_argument("--seed", type=int, default=1, help="another number gives other made-up data")
    arguments = parser.parse_args(argv)
    for name in arguments.only.split(",") if arguments.only else SCENES:
        if name not in SCENES:
            parser.error(f"there is no scene called {name}; there are {', '.join(SCENES)}")
        results, status = build(name, arguments.seed)
        folder = arguments.folder / name
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "results.json").write_text(json.dumps(results, separators=(",", ":")), encoding="utf-8")
        if status:
            (folder / "status.json").write_text(json.dumps(status), encoding="utf-8")
        write_page(results, folder / "index.html")
        print(f"{folder}: {len(results['samples'])} samples, {len(results['transfers'])} insertions, {len(results['loci'])} loci, "
              f"{(folder / 'index.html').stat().st_size / 1000:,.0f} kB")


if __name__ == "__main__":
    main()
