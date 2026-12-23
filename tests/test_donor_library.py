"""Checks the tool that joins viruses and transposons into one donor library."""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import make_donor_library as library  # noqa: E402

from wallaby import datasets  # noqa: E402


def test_the_library_holds_each_sequence_once_with_its_kind_and_shape(tmp_path):
    entries = [("NC_1", "HBV", "virus", True, "ACGT" * 40, ["NC_1\tx\tgene\t1\t100\t.\t+\t.\tID=g;Name=P"], {"Virus": "Hepatitis B virus"}),
               ("TE_1", "piggyBac", "transposon", False, "TTAA" * 30, [], {"Class": "DNA transposon"})]
    manifest = library.build(entries, tmp_path / "screen")
    assert manifest == [{"name": "NC_1", "label": "HBV", "kind": "virus", "circular": True, "length": 160, "info": {"Virus": "Hepatitis B virus"}},
                        {"name": "TE_1", "label": "piggyBac", "kind": "transposon", "circular": False, "length": 120, "info": {"Class": "DNA transposon"}}]
    found = library.records(tmp_path / "screen" / "donors.fa")
    assert [(name, len(sequence)) for name, _, sequence in found] == [("NC_1", 160), ("TE_1", 120)]
    assert (tmp_path / "screen" / "donors.gff").read_text().count("\n") == 2  # the version line and the one gene
    labels, kinds, circular = datasets.read_manifest(tmp_path / "screen" / "donors.json")
    assert labels["TE_1"] == "piggyBac" and kinds["NC_1"] == "virus" and circular == ("NC_1",)
    assert datasets.read_info(tmp_path / "screen" / "donors.json")["TE_1"] == {"Class": "DNA transposon"}


def test_a_name_used_twice_is_refused(tmp_path):
    entry = ("X", "a", "virus", False, "ACGT", [], {})
    try:
        library.build([entry, entry], tmp_path)
    except ValueError as error:
        assert "twice" in str(error)
    else:
        raise AssertionError("two sequences with one name must not be joined")


def dna(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_what_the_human_genome_has_too_is_masked_and_a_relative_is_left_out(tmp_path):
    rng = random.Random(5)
    human = dna(rng, 30000)
    (tmp_path / "human.fa").write_text(">chr1\n" + human + "\n")
    virus = dna(rng, 8000) + human[5000:5200] + dna(rng, 11800)  # 200 bases that the human genome has too, at 8000 to 8200
    relative = human[10000:10400] + dna(rng, 20)  # all of it is human
    entries = [("V1", "virusone", "virus", False, virus, ["V1\tx\tgene\t1\t100\t.\t+\t.\tID=a"], {}),
               ("R1", "relative", "transposon", False, relative, ["R1\tx\tgene\t1\t100\t.\t+\t.\tID=b"], {}),
               ("C1", "clean", "transposon", False, dna(rng, 2000), [], {})]
    kept, rows = library.mask(entries, tmp_path / "human.fa", tmp_path / "out", k=25, log=lambda *_: None)
    assert [each[0] for each in kept] == ["V1", "C1"]  # the relative of a human sequence is not a donor
    sequence = kept[0][4]
    assert len(sequence) == 20000 and sequence[8000:8200] == "N" * 200 and sequence.count("N") == 200
    assert rows["R1"]["action"] == "removed" and rows["V1"]["action"] == "masked" and rows["C1"]["action"] == "kept"
    assert "200 bases (1.0%)" in kept[0][6]["Human genome"] and "nothing of it" in kept[1][6]["Human genome"]
    library.build(kept, tmp_path / "out")
    assert "ID=b" not in (tmp_path / "out" / "donors.gff").read_text()  # nor are its genes
    assert library.recheck(tmp_path / "out", tmp_path / "human.fa") == 0  # what is written shares no 25-mer with the genome


def test_the_check_after_masking_finds_what_masking_missed(tmp_path):
    rng = random.Random(6)
    human = dna(rng, 20000)
    (tmp_path / "human.fa").write_text(">chr1\n" + human + "\n")
    out = tmp_path / "out"
    library.build([("V1", "v", "virus", False, dna(rng, 5000) + human[3000:3100] + dna(rng, 5000), [], {})], out)  # written without masking
    assert library.recheck(out, tmp_path / "human.fa") > 0


def test_a_stretch_the_genome_has_with_a_few_differences_is_masked_by_alignment(tmp_path):
    rng = random.Random(8)
    human = dna(rng, 30000)
    (tmp_path / "human.fa").write_text(">chr1\n" + human + "\n")
    stretch = list(human[5000:5300])
    for at in range(19, 300, 20):  # a difference every 20 bases: runs of 19 match, so no 25-mer is shared
        stretch[at] = "A" if stretch[at] != "A" else "C"
    virus = dna(rng, 6000) + "".join(stretch) + dna(rng, 6000)
    entries = [("V1", "v", "virus", False, virus, [], {})]
    exact, _ = library.mask(entries, tmp_path / "human.fa", tmp_path / "out", k=25, log=lambda *_: None)
    assert exact[0][4].count("N") == 0  # the exact k-mers find nothing
    aligned = library.mask_alignments(exact, tmp_path / "human.fa", tmp_path / "out", threads=2, log=lambda *_: None)
    masked = aligned[0][4]
    assert 200 <= masked.count("N") <= 330 and set(masked[6040:6260]) == {"N"}  # the stretch is masked, all but its edges, and nothing else
    assert masked[:5900] == virus[:5900] and masked[6400:] == virus[6400:]
    fact = library.with_fact(aligned[0], virus)[6]["Human genome"]
    assert "bases (" in fact and "exactly or with a few differences" in fact
    assert "nothing of it" in library.with_fact(entries[0], entries[0][4])[6]["Human genome"]
