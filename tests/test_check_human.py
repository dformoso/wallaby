"""The check that no donor sequence is found in the human genome."""
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import check_human  # noqa: E402

pytestmark = pytest.mark.skipif(not shutil.which("bwa") or not shutil.which("samtools"), reason="needs bwa and samtools")


def random_dna(length, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def fasta(path, records):
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records))
    return path


def make(tmp_path, planted=True):
    """A made-up human genome of three chromosomes and a library of two elements, the first of which has 200 bases in chr2 when `planted`."""
    element, other = random_dna(3000, 1), random_dna(2500, 2)
    chromosomes = [("chr1", random_dna(40000, 3)), ("chr2", random_dna(40000, 4)), ("chr3", "N" * 5000 + random_dna(20000, 5))]
    if planted:
        sequence = chromosomes[1][1]
        chromosomes[1] = ("chr2", sequence[:10000] + element[1000:1200].lower() + sequence[10200:])  # lower case, as in a soft-masked genome
    return fasta(tmp_path / "library.fa", [("tn_one", element), ("tn_two", other)]), fasta(tmp_path / "human.fa", chromosomes)


def test_a_stretch_the_genome_has_is_found_and_said_where(tmp_path):
    library, human = make(tmp_path)
    report = check_human.check(library, human, threads=2, log=lambda *_: None)
    assert not report["passed"]
    found = report["genome_to_library"]["sequences"]
    assert [each["name"] for each in found] == ["tn_one"]  # the other element has nothing in the genome
    region = found[0]["regions"][0]
    assert region["window"] == "chr2" and 9850 <= region["start"] <= 10200 and region["target"] == "tn_one"
    assert 1000 <= region["at"] <= 1200 + 150


def test_a_library_without_anything_of_the_genome_passes(tmp_path):
    library, human = make(tmp_path, planted=False)
    report = check_human.check(library, human, threads=2, log=lambda *_: None)
    assert report["passed"] and report["genome_to_library"]["found"] == 0
    assert report["genome_to_library"]["windows"] > 400  # windows with many unknown bases are left out, the rest are all tried


def test_the_other_way_round_gives_each_sequences_share(tmp_path):
    library, human = make(tmp_path)
    prefix = tmp_path / "human"
    subprocess.run(["bwa", "index", "-p", str(prefix), str(human)], check=True, capture_output=True)
    report = check_human.check(library, human, human_index=prefix, threads=2, log=lambda *_: None)
    shares = {each["name"]: each for each in report["library_to_genome"]["sequences"]}
    assert shares["tn_two"]["found"] == 0 and shares["tn_one"]["found"] >= 1
    assert 0 < shares["tn_one"]["share"] < 0.2  # 200 of 3000 bases
    assert shares["tn_one"]["human"][0]["at"].startswith("chr2:")


def test_the_command_line_says_passed_or_found_and_sets_the_status(tmp_path, capsys):
    library, human = make(tmp_path, planted=False)
    assert check_human.main([str(library), str(human), "--out", str(tmp_path / "r.json"), "--threads", "2"]) == 0
    assert "PASSED" in capsys.readouterr().out
    library, human = make(tmp_path)
    assert check_human.main([str(library), str(human), "--out", str(tmp_path / "r.json"), "--threads", "2"]) == 1
    assert "tn_one" in capsys.readouterr().out


def test_chance_grows_with_the_library_and_shrinks_with_the_length_asked_for():
    small, large = check_human.chance(20_000_000, 150, 700_000, 35), check_human.chance(20_000_000, 150, 62_000_000, 35)
    assert large / small == pytest.approx(62 / 0.7)
    assert check_human.chance(20_000_000, 150, 62_000_000, 30) > 1000 * check_human.chance(20_000_000, 150, 62_000_000, 35)


def test_a_human_genome_with_a_contig_that_is_a_virus_is_caught(tmp_path):
    """The case that made this check: UCSC's analysis set carries the Epstein-Barr virus as chrEBV, so EBV reads would align to the 'human' genome."""
    virus = random_dna(6000, 7)
    library = fasta(tmp_path / "library.fa", [("EBV", virus), ("tn", random_dna(2000, 8))])
    human = fasta(tmp_path / "human.fa", [("chr1", random_dna(30000, 9)), ("chrEBV", virus)])
    report = check_human.check(library, human, threads=2, log=lambda *_: None)
    assert not report["passed"] and [each["name"] for each in report["genome_to_library"]["sequences"]] == ["EBV"]
    assert report["genome_to_library"]["sequences"][0]["regions"][0]["window"] == "chrEBV"


def test_only_the_library_can_be_checked_against_the_genome(tmp_path):
    library, human = make(tmp_path)
    prefix = tmp_path / "human"
    subprocess.run(["bwa", "index", "-p", str(prefix), str(human)], check=True, capture_output=True)
    report = check_human.check(library, human, human_index=prefix, threads=2, log=lambda *_: None, genome=False)
    assert report["genome_to_library"]["windows"] == 0 and not report["passed"]  # the planted stretch is found from the library's side alone
    assert {each["name"]: each["found"] > 0 for each in report["library_to_genome"]["sequences"]} == {"tn_one": True, "tn_two": False}


def test_round5_check_human_regions_uses_span_and_align_uses_score_seed():
    import ast
    # [C8a] regions() must use hit["span"] instead of hit["aligned"]
    out = check_human.regions([{"window": "chr1", "start": 0, "target": "t", "aligned": 150, "span": 160, "score": 100, "at": 100}], 150)
    assert out[0]["to"] == 260
    # [C8b] library -> genome align() passes score and seed variables, not hardcoded 30, None
    src = (Path(__file__).resolve().parent.parent / "tools" / "check_human.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "align" and len(n.args) == 5]
    assert len(calls) == 2
    assert all(isinstance(c.args[3], ast.Name) and c.args[3].id == "score" and isinstance(c.args[4], ast.Name) and c.args[4].id == "seed" for c in calls)
