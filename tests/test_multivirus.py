"""Checks that a donor of several viruses is handled: each sequence with its own circularity, depth and name, and that every locus and
insertion says which virus it involves."""
import random

import pytest

pytest.importorskip("pysam")

from wallaby import datasets  # noqa: E402
from wallaby.evidence import read_evidence  # noqa: E402
from wallaby.loci import Calling, find_loci, merge_samples  # noqa: E402
from wallaby.pipeline import donor_depth, write_extended  # noqa: E402
from wallaby.rank import donor_junctions, rank_transfers  # noqa: E402
from wallaby.results import cohort_summary, describe  # noqa: E402

RNG = random.Random(8)
CALLING = Calling()


def dna(length):
    return "".join(RNG.choice("ACGT") for _ in range(length))


def sam(path, references, records):
    """SAM with several references. A record is (name, flag, reference, position, mapq, cigar, sequence)."""
    lines = ["@HD\tVN:1.6\tSO:unsorted"] + [f"@SQ\tSN:{name}\tLN:{length}" for name, length in references]
    for name, flag, reference, position, mapq, cigar, sequence in records:
        mapped = not flag & 4
        lines.append("\t".join([name, str(flag), reference if position else "*", str(position), str(mapq), cigar if mapped else "*", "*", "0", "0",
                                sequence, "I" * len(sequence), "AS:i:90" if mapped else "XX:i:0"]))
    path.write_text("\n".join(lines) + "\n")
    return path


def crossing_pairs(virus, name, place, count):
    """`count` fragments with one mate on the virus and the other on the recipient near `place`: (donor records, recipient records)."""
    donor, recipient = [], []
    for number in range(count):
        label, (one, two) = f"{name}{number}", (dna(100), dna(100))
        donor += [(label, 73, virus, 500 + 7 * number, 60, "100M", one), (label, 133, virus, 0, 0, "*", two)]
        recipient += [(label, 69, "chr1", 0, 0, "*", one), (label, 137, "chr1", place + 20 * number, 60, "100M", two)]
    return donor, recipient


def two_virus_evidence(tmp_path):
    first_donor, first_recipient = crossing_pairs("virusA", "a", 100_000, 5)
    second_donor, second_recipient = crossing_pairs("virusB", "b", 700_000, 4)
    donor = sam(tmp_path / "donor.sam", [("virusA", 3000), ("virusB", 5000)], first_donor + second_donor)
    recipient = sam(tmp_path / "recipient.sam", [("chr1", 1_000_000)], first_recipient + second_recipient)
    return read_evidence("s", donor, recipient)[0]


def test_each_locus_says_which_virus_it_involves(tmp_path):
    loci = find_loci(two_virus_evidence(tmp_path), CALLING)
    assert sorted((each["start"] // 100_000, each["viruses"]) for each in loci) == [(1, {"virusA": 5}), (7, {"virusB": 4})]


def test_each_transfer_names_its_virus_and_the_headline_counts_each(tmp_path):
    loci = [{**each, "sample": "s", "key": f"s:{each['id']}"} for each in find_loci(two_virus_evidence(tmp_path), CALLING)]
    transfers = merge_samples(loci, CALLING)
    assert {each["virus"] for each in transfers} == {"virusA", "virusB"}
    ranked = rank_transfers(transfers, loci, CALLING, 1, "viruses", None, {"virusA": "HBV", "virusB": "HPV16"})
    assert all(any(label in line for line in each["why"] for label in ("HBV", "HPV16")) or each["why"] for each in ranked)
    for each in ranked:
        each["tier"], each["tier_label"], each["genes"] = 1, "Confirmed", ""  # as results.assemble has named them by now
    headline, _ = describe(ranked, "viruses", "hg38", [{"name": "s"}], labels={"virusA": "HBV", "virusB": "HPV16"})
    assert "HBV 1" in headline and "HPV16 1" in headline and "hg38" in headline
    assert cohort_summary(ranked, [{"stage": "done"}], {"genes": []})["by_virus"] == {"virusA": {"insertions": 1, "samples": 1},
                                                                                   "virusB": {"insertions": 1, "samples": 1}}


def test_a_single_virus_dataset_keeps_its_own_name_in_the_headline():
    one = {"tier": 1, "tier_label": "Confirmed", "chr": "chr1", "samples": ["s"], "genes": "", "breakpoint": None, "resolved": False,
           "discordant": 0, "both_flanks": False, "n_samples": 1, "why": ["x"], "virus": "NC_001526.4"}
    headline, _ = describe([one], "hpv16", "hg38", [{"name": "s"}], labels={"NC_001526.4": "HPV16"})
    assert headline == "1 putative hpv16 gene transfer into hg38, in s"


def test_depth_is_kept_for_each_sequence_and_a_circular_one_is_folded_back(tmp_path):
    records = [("r1", 0, "linear", 1, 60, "100M", dna(100)), ("r2", 0, "linear", 51, 60, "100M", dna(100)),
               ("r3", 0, "ring", 951, 60, "100M", dna(100)),  # runs 50 bases past the end of the ring of 1000 (a copy of 100 is attached)
               ("r4", 0, "ring", 1, 60, "100M", dna(100))]
    path = sam(tmp_path / "donor.sam", [("linear", 300), ("ring", 1100)], records)
    found = donor_depth(path, (("ring", 1000),), size=100)
    linear, ring = found["contigs"]
    assert (linear["name"], linear["length"], linear["reads"]) == ("linear", 300, 2) and ring["length"] == 1000 and ring["reads"] == 2
    assert linear["mean"] == [1.5, 1.0, 0.0] or linear["mean"][0] == pytest.approx(1.5)
    assert ring["mean"][0] == pytest.approx(1.5) and ring["mean"][9] == pytest.approx(0.5)  # the first 50 bases are read by r3 as well
    assert found["mean"] == linear["mean"] + ring["mean"]


def test_only_the_circular_sequences_are_extended(tmp_path):
    source = tmp_path / "viruses.fa"
    source.write_text(">ring\nACGTACGTAC\n>line\nTTTTGGGGCC\n")
    out = tmp_path / "out.fa"
    write_extended(source, out, padding=4, only={"ring"})
    assert out.read_text() == ">ring\nACGTACGTACACGT\n>line\nTTTTGGGGCC\n"
    write_extended(source, out, padding=4)
    assert out.read_text() == ">ring\nACGTACGTACACGT\n>line\nTTTTGGGGCCTTTT\n"


def test_which_sequences_are_circular_comes_from_the_annotation_or_the_dataset(tmp_path):
    gff = tmp_path / "x.gff"
    gff.write_text("##gff-version 3\nA\tx\tregion\t1\t10\t.\t+\t.\tID=a;Is_circular=true\nB\tx\tregion\t1\t10\t.\t+\t.\tID=b\nC\tx\tregion\t1\t9\t.\t+\t.\tIs_circular=true\n")
    assert datasets.circular_sequences(gff) == ("A", "C") and datasets.is_circular(gff)
    assert datasets.circular_names(True, ["A", "B"]) == ("A", "B") and datasets.circular_names(False, ["A", "B"]) == ()
    assert datasets.circular_names(("B", "Z"), ["A", "B"]) == ("B",)
    assert datasets.circular_sequences(tmp_path / "missing.gff") == ()


def test_labels_come_from_the_headers_of_the_donor_fasta(tmp_path):
    fasta = tmp_path / "v.fa"
    fasta.write_text(">NC_001526.4 Human papillomavirus type 16, complete genome\nACGT\n>NC_003977.2\nACGT\n")
    assert datasets.read_labels(fasta) == {"NC_001526.4": "Human papillomavirus type 16", "NC_003977.2": "NC_003977.2"}


def test_a_dataset_file_can_list_the_circular_sequences_and_name_them(tmp_path):
    (tmp_path / "d.toml").write_text('name = "mix"\ndonor = "a.fa"\nrecipient = "b.fa"\ndonor_circular = ["A"]\n\n[labels]\nA = "HPV16"\n')
    dataset = datasets.from_toml(tmp_path / "d.toml")
    assert dataset.donor_circular == ("A",) and dataset.donor_labels == {"A": "HPV16"}


def test_a_screen_of_many_donors_gives_the_reads_and_insertions_of_each_against_each_sample():
    from wallaby.results import Findings, screen_table
    contigs = [{"name": "A", "label": "HBV", "kind": "virus", "length": 3200, "circular": True},
               {"name": "B", "label": "piggyBac", "kind": "transposon", "length": 2500, "circular": False},
               {"name": "C", "label": "Tol2", "kind": "transposon", "length": 4700, "circular": False}]
    depth = lambda counts: {"contigs": [{"name": name, "length": 1, "reads": count, "mean": []} for name, count in counts.items()]}
    results = {"s1": {"quality": {"sequenced": 2_000_000}, "donor_depth": depth({"A": 400, "B": 0, "C": 2})},
               "s2": {"quality": {"sequenced": 1_000_000}, "donor_depth": depth({"A": 0, "B": 0, "C": 0})}}
    found = Findings(dataset="x", samples=["s1", "s2"], results=results, donor_name="d", donor_length=1, donor_genes=[], recipient_name="r",
                     chromosomes=[], contigs=contigs)
    transfers = [{"tier": 1, "virus": "A", "samples": ["s1"]}, {"tier": 4, "virus": "C", "samples": ["s1"]}]
    table = screen_table(found, [{"name": "s1"}, {"name": "s2"}], transfers)
    assert {(each["donor"], each["sample"]) for each in table["cells"]} == {("A", "s1"), ("C", "s1")}  # only cells with reads or an insertion
    cell = next(each for each in table["cells"] if each["donor"] == "A")
    assert (cell["reads"], cell["per_million"], cell["insertions"]) == (400, 200.0, 1)
    assert [each["donor"] for each in table["by_donor"]] == ["A", "C"] and table["by_donor"][0]["insertions"] == 1
    assert [each["kind"] for each in table["donors"]] == ["virus", "transposon", "transposon"]
    assert screen_table(Findings(dataset="x", samples=[], results={}, donor_name="d", donor_length=1, donor_genes=[], recipient_name="r",
                                 chromosomes=[], contigs=contigs[:1]), [], []) is None


def test_the_seed_grows_with_the_size_of_the_donor_so_that_few_unrelated_pairs_pass():
    from wallaby.pipeline import auto_seed
    assert auto_seed(7906) == 15 and auto_seed(9181) == 15  # one virus: the aligner's own seed length is kept
    assert auto_seed(172_000) == 18  # EBV
    assert 19 <= auto_seed(2_500_000) <= 20  # all the viruses and transposons that are known, some megabases
    assert auto_seed(400_000_000) == 23 and auto_seed(10 ** 12) == 29  # every virus in RefSeq is about 400 megabases


def test_a_manifest_names_kinds_and_circular_sequences_of_a_large_donor(tmp_path):
    manifest = tmp_path / "donors.json"
    manifest.write_text('[{"name": "A", "label": "HBV", "kind": "virus", "circular": true},'
                        ' {"name": "B", "label": "piggyBac", "kind": "transposon"}]')
    (tmp_path / "d.toml").write_text(f'name = "all"\ndonor = "{(tmp_path / "d.fa").as_posix()}"\nrecipient = "{(tmp_path / "r.fa").as_posix()}"\n'
                                     f'donor_manifest = "{manifest.as_posix()}"\n[labels]\nB = "PB"\n')
    dataset = datasets.from_toml(tmp_path / "d.toml")
    assert dataset.donor_labels == {"A": "HBV", "B": "PB"} and dataset.donor_kinds == {"A": "virus", "B": "transposon"}
    assert dataset.donor_circular == ("A",)
