"""Checks the tool that masks a library of donor elements wherever its k-mers occur in a genome, on genomes of a few thousand bases."""
import gzip
import random
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import mask_library  # noqa: E402

K = 20
COMPLEMENT = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def dna(length, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def revcomp(text):
    return text.translate(COMPLEMENT)[::-1]


def planted(text, start, end, reverse=False):
    """text[start:end] (or its reverse complement) as it is put in a genome: with a base on each side that is not the one that follows
    it in `text`, so that by chance no window runs on into the filler and matches (one base in four would)."""
    piece = text[start:end]
    before, after = (text[start - 1] if start else ""), (text[end] if end < len(text) else "")
    if reverse:
        piece, before, after = revcomp(piece), revcomp(after), revcomp(before)
    return ("A" if before != "A" else "C") * bool(before) + piece + ("A" if after != "A" else "C") * bool(after)


def write_fasta(path, records, width=60, lower=False, gz=False):
    lines = []
    for header, text in records:
        text = text.lower() if lower else text
        lines.append(f">{header}")
        lines += [text[at:at + width] for at in range(0, len(text), width)]
    data = ("\n".join(lines) + "\n").encode()
    Path(path).write_bytes(gzip.compress(data) if gz else data)
    return Path(path)


def read_fasta(path):
    found, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            found[name] = ""
        else:
            found[name] += line
    return found


def table(path):
    rows = [line.split("\t") for line in Path(path).read_text().splitlines()]
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def code_of(text):
    return int("".join(str("ACGT".index(base)) for base in text), 4)


def naive_codes(text, k):
    """{position: canonical code} of the windows of A, C, G and T only, by the definition."""
    found = {}
    for at in range(len(text) - k + 1):
        window = text[at:at + k]
        if set(window) <= set("ACGT"):
            found[at] = min(code_of(window), code_of(revcomp(window)))
    return found


def test_window_codes_follow_the_definition_for_either_case_and_skip_ambiguous_bases():
    text = dna(100, 1) + "N" + dna(60, 2) + "R" + dna(50, 3)  # an N at 100, an R at 161
    for variant in (text, text.lower()):
        codes, starts = mask_library.window_codes(variant.encode(), K)
        assert dict(zip(starts.tolist(), codes.tolist())) == naive_codes(text, K)
        assert set(range(81, 101)).isdisjoint(starts.tolist()) and set(range(142, 162)).isdisjoint(starts.tolist())  # no window over a bad base
    codes, _ = mask_library.window_codes(revcomp(text).encode(), K)
    assert sorted(codes.tolist()) == sorted(naive_codes(text, K).values())  # the other strand gives the same numbers


def test_short_or_all_ambiguous_sequences_have_no_windows():
    for text in (b"", b"ACGT", b"N" * 100, b"ACGTN" * 3):
        codes, starts = mask_library.window_codes(text, K)
        assert codes.size == 0 and starts.size == 0


def test_the_hash_set_answers_like_a_python_dict_for_members_and_strangers():
    rng = np.random.default_rng(5)
    members = np.unique(rng.integers(0, 2 ** 40, size=5000, dtype=np.uint64))
    members = members[rng.permutation(members.size)]  # the position in this array is what is returned
    queries = np.concatenate([members[::3], rng.integers(0, 2 ** 40, size=5000, dtype=np.uint64)])
    found = mask_library.KmerSet(members).lookup(queries)
    index = {int(code): at for at, code in enumerate(members)}
    assert found.tolist() == [index.get(int(code), -1) for code in queries]
    assert (found[:len(members[::3])] >= 0).all() and (found >= 0).sum() < queries.size


def test_an_empty_set_and_the_one_reserved_code():
    assert mask_library.KmerSet(np.empty(0, dtype=np.uint64)).lookup(np.array([1, 2, 3], dtype=np.uint64)).tolist() == [-1, -1, -1]
    with pytest.raises(ValueError):
        mask_library.KmerSet(np.array([2 ** 64 - 1], dtype=np.uint64))


@pytest.mark.parametrize("chunk", [20, 33, 100, 4096])
def test_chunks_cover_every_window_once_and_never_join_two_sequences(tmp_path, chunk):
    sequences = {"chr1": dna(1003, 1), "chr2": dna(57, 2), "tiny": dna(11, 3), "chr3": dna(400, 4)}
    path = write_fasta(tmp_path / "g.fa", [(f"{name} some words", text) for name, text in sequences.items()], width=37)
    windows = {}
    for name, start, data in mask_library.genome_chunks(path, K, chunk):
        assert data.decode() == sequences[name][start:start + len(data)]  # a chunk is a piece of one sequence, at the place it says
        windows[name] = windows.get(name, 0) + mask_library.window_codes(data, K)[1].size
    assert windows == {"chr1": 1003 - K + 1, "chr2": 57 - K + 1, "chr3": 400 - K + 1}  # every window of every sequence once; "tiny" has none


def test_a_gzip_file_is_read_whatever_its_name_is(tmp_path):
    text = dna(500, 6)
    plain = write_fasta(tmp_path / "plain.fa", [("s", text)])
    zipped = write_fasta(tmp_path / "zipped.fa", [("s", text)], gz=True)  # gzip inside, no .gz in the name
    assert list(mask_library.genome_chunks(zipped, K, 10_000)) == list(mask_library.genome_chunks(plain, K, 10_000))
    assert mask_library.read_fasta(zipped) == mask_library.read_fasta(plain) == [("s", text.encode())]


def test_copies_on_either_strand_are_masked_and_nothing_else_is(tmp_path):
    a, b, c = dna(400, 11), dna(300, 12), dna(250, 13)
    library = write_fasta(tmp_path / "lib.fa", [("A first element", a), ("B second element", b), ("C third element", c)])
    chr1 = dna(3000, 21) + planted(a, 100, 160) + dna(2000, 22)
    chr2 = dna(1500, 23) + planted(b, 50, 130, reverse=True) + dna(900, 24)
    genome = write_fasta(tmp_path / "genome.fa", [("chr1 test", chr1), ("chr2", chr2)])
    out = tmp_path / "out.fa"
    assert mask_library.main([str(library), str(genome), "-o", str(out), "-q"]) == 0
    masked = read_fasta(out)
    assert masked["A"] == a[:100] + "N" * 60 + a[160:]  # a stretch of 60 is 41 windows of 20, and they cover exactly the 60
    assert masked["B"] == b[:50] + "N" * 80 + b[130:]  # found on the other strand
    assert masked["C"] == c
    assert [line for line in out.read_text().splitlines() if line.startswith(">")] == [">A first element", ">B second element", ">C third element"]
    elements = {row["element"]: row for row in table(tmp_path / "out.report.tsv")}
    assert (elements["A"]["masked_bp"], elements["A"]["action"], elements["A"]["windows_hit"]) == ("60", "masked", "41")
    assert (elements["B"]["masked_bp"], elements["B"]["masked_fraction"]) == ("80", f"{80 / 300:.4f}")
    assert (elements["C"]["masked_bp"], elements["C"]["action"], elements["C"]["intervals"]) == ("0", "kept", "0")
    stretches = {row["element"]: row for row in table(tmp_path / "out.intervals.tsv")}
    assert set(stretches) == {"A", "B"}
    assert (stretches["A"]["start"], stretches["A"]["end"]) == ("101", "160")  # 1-based, inclusive
    assert stretches["A"]["found_at"] == f"genome.fa:chr1:{chr1.index(a[100:120]) + 1}"  # the reason: where the first k-mer of the stretch is
    assert (stretches["B"]["start"], stretches["B"]["end"]) == ("51", "130")
    assert stretches["B"]["found_at"] == f"genome.fa:chr2:{chr2.index(revcomp(b[50:70])) + 1}"
    assert (stretches["A"]["genome_copies_min"], stretches["A"]["genome_copies_max"]) == ("1", "1")


@pytest.mark.parametrize("chunk", [20, 33, 57, 128, 10 ** 9])
@pytest.mark.parametrize("layout", [{"width": 61, "lower": True, "gz": True}, {"width": 7, "lower": False, "gz": False}])
def test_the_chunk_size_the_line_width_case_and_gzip_change_nothing(tmp_path, chunk, layout):
    a = dna(500, 31)
    genome = [("one", dna(700, 33) + planted(a, 200, 290) + dna(400, 34) + planted(a, 300, 340, reverse=True)), ("two", planted(a, 0, 25) + dna(200, 35))]
    library = mask_library.Library(mask_library.read_fasta(write_fasta(tmp_path / "lib.fa", [("A", a), ("B", dna(300, 32))])), K)
    (tmp_path / "plain").mkdir()
    (tmp_path / "other").mkdir()  # the same file name, so that the places found read the same
    reference = mask_library.scan_genomes(library, [write_fasta(tmp_path / "plain" / "g.fa", genome, width=10 ** 6)], chunk_bases=10 ** 9)
    copies, first_at, bases = mask_library.scan_genomes(library, [write_fasta(tmp_path / "other" / "g.fa", genome, **layout)], chunk_bases=chunk)
    assert copies.tolist() == reference[0].tolist() and first_at == reference[1] and bases == reference[2] == sum(len(text) for _, text in genome)
    assert copies.max() == 1 and int((copies > 0).sum()) == (90 - K + 1) + (40 - K + 1) + (25 - K + 1)  # each window of the library once, none twice


def test_no_window_joins_two_sequences_or_crosses_an_n(tmp_path):
    a = dna(300, 41)
    genome = write_fasta(tmp_path / "g.fa", [("chr1", dna(500, 42) + planted(a, 40, 50)), ("chr2", planted(a, 50, 60) + dna(500, 43)),  # a[40:60] is cut in two
                                             ("chr3", dna(100, 44) + planted(a, 100, 110) + "N" + planted(a, 111, 130) + dna(100, 45)),  # an N inside a[100:130]
                                             ("chr4", dna(200, 46) + planted(a, 140, 170))])  # this one is whole: 11 windows
    library = mask_library.Library([("A", a.encode())], K)
    copies, _, _ = mask_library.scan_genomes(library, [genome], chunk_bases=64)
    assert int((copies > 0).sum()) == 11 and copies.sum() == 11


def test_repeated_k_mers_are_counted_and_the_first_place_is_the_earliest_file_and_position(tmp_path):
    a = dna(200, 51)
    head = dna(100, 52)
    first = write_fasta(tmp_path / "first.fa", [("x", head + planted(a, 20, 60) + dna(50, 53) + planted(a, 20, 60))])
    second = write_fasta(tmp_path / "second.fa", [("y", planted(a, 20, 60))])
    library = mask_library.Library([("A", a.encode())], K)
    copies, first_at, _ = mask_library.scan_genomes(library, [first, second], chunk_bases=80)
    assert set(copies[copies > 0].tolist()) == {3} and int((copies > 0).sum()) == 21
    assert {place for place in first_at if place} == {f"first.fa:x:{len(head) + 1 + 1 + at}" for at in range(21)}  # past the head and the one base before the piece


def test_an_element_that_is_mostly_masked_is_removed_unless_the_threshold_lets_it_stay(tmp_path):
    a, b = dna(300, 61), dna(300, 62)
    library = write_fasta(tmp_path / "lib.fa", [("A", a), ("B", b)])
    genome = write_fasta(tmp_path / "g.fa", [("c", planted(a, 0, 240) + dna(100, 63) + planted(b, 0, 30))])
    mask_library.main([str(library), str(genome), "-o", str(tmp_path / "default.fa"), "-q"])
    assert read_fasta(tmp_path / "default.fa") == {"B": "N" * 30 + b[30:]}  # A is 80% masked and gone
    rows = {row["element"]: row for row in table(tmp_path / "default.report.tsv")}
    assert (rows["A"]["action"], rows["A"]["masked_bp"], rows["B"]["action"]) == ("removed", "240", "masked")  # a removed element is still reported
    mask_library.main([str(library), str(genome), "-o", str(tmp_path / "all.fa"), "--max-masked-fraction", "1", "-q"])
    assert read_fasta(tmp_path / "all.fa")["A"] == "N" * 240 + a[240:]
    mask_library.main([str(library), str(genome), "-o", str(tmp_path / "strict.fa"), "--max-masked-fraction", "0.05", "-q"])
    assert read_fasta(tmp_path / "strict.fa") == {}  # B has 10% masked


def test_library_elements_with_ambiguous_bases_or_shorter_than_k_are_handled(tmp_path):
    a = dna(200, 71)
    odd = a[:90] + "N" + a[91:]  # one N in the middle
    library = write_fasta(tmp_path / "lib.fa", [("odd", odd), ("short", "ACGTACGTAC"), ("lower", a.lower())])
    genome = write_fasta(tmp_path / "g.fa", [("c", dna(100, 72) + planted(a, 60, 130) + dna(100, 73))])
    mask_library.main([str(library), str(genome), "-o", str(tmp_path / "out.fa"), "-q"])
    masked = read_fasta(tmp_path / "out.fa")
    assert masked["odd"] == a[:60] + "N" * 30 + "N" + "N" * 39 + a[130:]  # the N stays; the windows over it cannot be hit, the others around it are
    assert masked["short"] == "ACGTACGTAC" and masked["lower"] == a[:60] + "N" * 70 + a[130:]  # output is upper case
    rows = {row["element"]: row for row in table(tmp_path / "out.report.tsv")}
    assert rows["short"]["windows"] == "0" and rows["short"]["action"] == "kept"
    assert rows["odd"]["windows"] == str(200 - K + 1 - K) and rows["odd"]["windows_hit"] == str(70 - K + 1 - K)  # 20 windows hold the N, and cannot be hit


def test_a_k_that_is_not_usable_or_a_threshold_out_of_range_is_refused(tmp_path):
    library, genome = write_fasta(tmp_path / "l.fa", [("A", dna(100, 81))]), write_fasta(tmp_path / "g.fa", [("c", dna(100, 82))])
    for bad in (["-k", "7"], ["-k", "32"], ["--max-masked-fraction", "1.5"], ["--chunk-bases", "30"]):
        with pytest.raises(SystemExit):
            mask_library.main([str(library), str(genome), "-q", *bad])


def test_the_masked_library_gets_its_name_from_the_library_when_none_is_given(tmp_path):
    library = write_fasta(tmp_path / "set.fa", [("A", dna(100, 91))], gz=True)
    mask_library.main([str(library), str(write_fasta(tmp_path / "g.fa", [("c", dna(100, 92))])), "-q"])
    assert (tmp_path / "set.masked.fa").exists() and (tmp_path / "set.masked.report.tsv").exists() and (tmp_path / "set.masked.intervals.tsv").exists()


# ---- the check against a human genome: shares of k-mers, low-complexity k-mers, removal, and a real human stretch planted in a made-up element
HG38 = Path(__file__).resolve().parent.parent / "data" / "ref_genomes" / "human" / "hg38.analysisSet.fa.gz"
# 150 bases of the human reference, hg38 chr1:290,001-290,150 (upper case in the analysis set, that is not repeat-masked, and not low-complexity)
HUMAN_150 = ("TAAGCTGCTAAGGTTTGGTGGTTACAGAGTGTGCGGTGAAATGATGTCTACATCACAGTCCAACATTCACAGAGTTTAAAAGCCTACCAAGAATCAAGACAGACACAAATACCTAACATAGACGTTTGTATATGATAAGAGAGCCAGAGT")


def differ(*avoid):
    """A base that is none of `avoid`."""
    return next(base for base in "ACGT" if base not in avoid)


def naive_dust(window):
    """The score by its definition: pairs of equal triplets over the number of triplets less one."""
    triplets = [window[at:at + 3] for at in range(len(window) - 2)]
    pairs = sum(triplets[i] == triplets[j] for i in range(len(triplets)) for j in range(i + 1, len(triplets)))
    return pairs / (len(triplets) - 1)


def test_the_dust_style_score_follows_its_definition_and_separates_repeats_from_random_sequence():
    assert mask_library.dust_scores(b"A" * 25, 25).tolist() == [11.5]
    assert mask_library.dust_scores(b"AT" * 12 + b"A", 25).tolist() == [5.5]
    text = dna(300, 111) + "TA" * 30 + dna(100, 112) + "N" + dna(60, 113) + "A" * 40
    scores = mask_library.dust_scores(text.encode(), 25)
    _, starts = mask_library.window_codes(text.encode(), 25)
    for at in starts.tolist():  # the windows without an N, as the library uses them
        assert scores[at] == pytest.approx(naive_dust(text[at:at + 25]))
    assert max(scores[at] for at in range(0, 270)) < 2.0  # random sequence is nowhere near the threshold
    assert min(scores[at] for at in range(300, 336)) >= 2.0 and scores[-1] == 11.5  # nor are the repeats under it


def test_a_low_complexity_stretch_in_the_genome_is_masked_but_does_not_count_against_the_sequence(tmp_path):
    element = dna(400, 121) + "A" * 40  # a poly(A) tail
    library = write_fasta(tmp_path / "lib.fa", [("tailed", element)])
    genome = write_fasta(tmp_path / "g.fa", [("c", dna(500, 122) + "A" * 60 + dna(500, 123))])
    common = [str(library), str(genome), "-k", "25", "--max-shared-share", "0.02", "-q"]
    mask_library.main([*common, "-o", str(tmp_path / "default.fa")])
    row = table(tmp_path / "default.report.tsv")[0]
    assert (row["action"], row["shared_kmers"], row["share"], row["masked_bp"]) == ("masked", "0", "0.0000", "40")  # the tail goes, the sequence stays
    assert read_fasta(tmp_path / "default.fa")["tailed"] == element[:400] + "N" * 40
    low = sum(naive_dust(element[at:at + 25]) >= 2.0 for at in range(len(element) - 24))  # the 16 windows inside the tail and those that reach into it
    assert int(row["windows_hit"]) == 16 and int(row["kmers"]) == int(row["windows"]) - low and low >= 16  # the ones that are low-complexity are not counted
    mask_library.main([*common, "--dust", "0", "-o", str(tmp_path / "counted.fa")])
    row = table(tmp_path / "counted.report.tsv")[0]
    assert (row["action"], row["shared_kmers"]) == ("removed", "16")  # 16 of 416 k-mers is 3.8%, over the 2%


@pytest.mark.parametrize("strand", ["same", "other"])
def test_a_made_up_element_with_a_stretch_of_the_human_genome_is_removed_or_masked_and_nothing_shared_is_left(tmp_path, strand):
    base_long, base_short, clean = dna(900, 131), dna(900, 132), dna(800, 133)
    human = HUMAN_150 if strand == "same" else revcomp(HUMAN_150)
    left, right = dna(2000, 134), dna(2000, 135)
    # the bases next to the planted stretch in the library are not the ones next to it in the genome, so that no window runs on by chance
    before = left[-1] if strand == "same" else revcomp(right[0])  # the genome's base before the stretch, as seen from the stretch's own strand
    after = right[0] if strand == "same" else revcomp(left[-1])
    long_one = base_long[:400] + differ(before) + HUMAN_150 + differ(after) + base_long[400:]  # 150 human bases of 1,052: 126 of 1,028 windows of 25
    short_one = base_short[:500] + differ(HUMAN_150[39]) + HUMAN_150[40:70] + differ(HUMAN_150[70]) + base_short[500:]  # 30 human bases: 6 of 908 windows
    genome = write_fasta(tmp_path / "hg_like.fa", [("chr1", left + human + right)])
    library = write_fasta(tmp_path / "lib.fa", [("long_one", long_one), ("short_one", short_one), ("clean", clean)])
    out, summary = tmp_path / "library.fa", tmp_path / "summary.json"
    arguments = ["-k", "25", "--max-shared-share", "0.02", "-q"]
    assert mask_library.main([str(library), str(genome), *arguments, "-o", str(out), "--summary", str(summary)]) == 0
    rows = {row["element"]: row for row in table(tmp_path / "library.report.tsv")}
    assert (rows["long_one"]["action"], rows["long_one"]["shared_kmers"], rows["long_one"]["kmers"]) == ("removed", "126", "1028")  # 12% of its 25-mers are human
    assert (rows["short_one"]["action"], rows["short_one"]["shared_kmers"], rows["short_one"]["masked_bp"]) == ("masked", "6", "30")  # 0.7%: masked and kept
    assert rows["clean"]["action"] == "kept"
    written = read_fasta(out)
    assert list(written) == ["short_one", "clean"] and written["clean"] == clean
    assert written["short_one"].count("N") == 30 and written["short_one"][501:531] == "N" * 30
    assert json_of(summary)["removed"] == 1 and json_of(summary)["masked"] == 1 and json_of(summary)["kept"] == 1
    # the check on the library that was written: nothing in common with the genome, on either strand
    again = tmp_path / "again.json"
    mask_library.main([str(out), str(genome), *arguments, "-o", str(tmp_path / "again.fa"), "--summary", str(again)])
    assert json_of(again)["windows_shared"] == 0 and json_of(again)["removed"] == 0 and json_of(again)["masked_bases"] == 0
    assert read_fasta(tmp_path / "again.fa") == written


def json_of(path):
    import json
    return json.loads(Path(path).read_text())


def test_the_human_stretch_used_by_these_tests_is_in_hg38_when_hg38_is_here():
    if not HG38.exists():
        pytest.skip("hg38 is not on this machine")
    with gzip.open(HG38, "rb") as handle:
        assert handle.readline().startswith(b">chr1")
        bases = b""
        while len(bases) < 290_150:
            bases += handle.readline().strip()
    assert bases[290_000:290_150].decode() == HUMAN_150
    assert mask_library.dust_scores(HUMAN_150.encode(), 25).max() < 1.0
