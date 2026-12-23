"""Tests of the read simulator, on a tiny genome so that each one runs in a few seconds."""
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from wallaby import simulate  # noqa: E402

PAIRS, READ_LENGTH, FLANK_CHECK = 6000, 100, 12
OPTIONS = ["--recipient-mbp", "0.3", "--samples", "2", "--pairs", str(PAIRS), "--sites", "4",
           "--chunk-pairs", "4000"]
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(text):
    """Returns the reverse complement of a string of bases."""
    return text.translate(COMPLEMENT)[::-1]


def distance(first, second):
    """Returns the number of places where two strings of the same length differ."""
    return sum(a != b for a, b in zip(first, second))


def read_fasta(path):
    """Returns {name: sequence} of a FASTA file."""
    records = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = []
        else:
            records[name].append(line)
    return {name: "".join(parts) for name, parts in records.items()}


def read_fastq(path):
    """Returns the (name, sequence, quality) of every record of a gzipped FASTQ file."""
    with gzip.open(path, "rt") as file:
        lines = file.read().splitlines()
    assert len(lines) % 4 == 0 and set(lines[2::4]) == {"+"}
    return list(zip(lines[0::4], lines[1::4], lines[3::4]))


def read_table(path):
    """Returns the rows of a gzipped tab-separated file as dictionaries."""
    with gzip.open(path, "rt") as file:
        lines = file.read().splitlines()
    return [dict(zip(lines[0].split("\t"), line.split("\t"))) for line in lines[1:]]


def run(folder, *extra):
    """Runs the simulator with the small default options, and returns the folder."""
    simulate.main([str(folder), *OPTIONS, *extra])
    return folder


def decompressed(folder):
    """Returns every FASTQ and fragments file of a folder, decompressed."""
    contents = {}
    for path in sorted(folder.glob("*.gz")):
        with gzip.open(path) as file:
            contents[path.name] = file.read()
    return contents


def insert_of(site, donor):
    """Returns the donor piece of a site as it sits in the recipient."""
    insert = donor[site["donor_start"] - 1:site["donor_end"]]
    return insert if site["orientation"] == "+" else reverse_complement(insert)


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    """One small simulation that most tests look at."""
    return run(tmp_path_factory.mktemp("simulation"))


@pytest.fixture(scope="module")
def truth(folder):
    """The truth of the shared simulation."""
    return json.loads((folder / "truth.json").read_text())


@pytest.fixture(scope="module")
def genomes(folder):
    """The recipient and the donor sequences of the shared simulation."""
    return read_fasta(folder / "recipient.fa"), next(iter(read_fasta(folder / "donor.fa").values()))


@pytest.fixture(scope="module")
def reads(folder):
    """The reads of the shared simulation as {sample: [(name1, seq1, qual1), ...], ...} for each mate."""
    return {
        (sample, mate): read_fastq(folder / f"{sample}_R{mate}.fastq.gz")
        for sample in ("sample_01", "sample_02") for mate in (1, 2)
    }


@pytest.fixture(scope="module")
def fragments(folder):
    """The chimeric pairs table of the shared simulation."""
    return read_table(folder / "truth_fragments.tsv.gz")


def test_writes_the_expected_files(folder):
    names = {path.name for path in folder.iterdir()}
    reads = {f"sample_0{sample}_R{mate}.fastq.gz" for sample in (1, 2) for mate in (1, 2)}
    assert names == {"recipient.fa", "recipient.gtf", "donor.fa", "donor.gff", "truth.json",
                     "truth_fragments.tsv.gz", *reads}


def test_donor_files_are_copies(folder):
    assert (folder / "donor.fa").read_bytes() == simulate.DONOR.read_bytes()
    assert (folder / "donor.gff").read_bytes() == simulate.DONOR.with_suffix(".gff").read_bytes()


def test_fastq_records(reads):
    for (sample, mate), records in reads.items():
        assert len(records) == PAIRS
        names = [name for name, _, _ in records]
        assert names == [f"@{sample}.{number:09d}/{mate}" for number in range(1, PAIRS + 1)]
        for _, sequence, quality in records:
            assert len(sequence) == len(quality) == READ_LENGTH
            assert set(sequence) <= set("ACGTN")
            assert all(35 <= ord(char) <= 74 for char in quality)
        assert all(quality[sequence.index("N")] == "#" for _, sequence, quality in records if "N" in sequence)


def test_mates_share_names(reads):
    for sample in ("sample_01", "sample_02"):
        first, second = reads[sample, 1], reads[sample, 2]
        assert [name[:-2] for name, _, _ in first] == [name[:-2] for name, _, _ in second]


def test_recipient_chromosomes(folder, truth):
    lines = (folder / "recipient.fa").read_text().splitlines()
    genome = read_fasta(folder / "recipient.fa")
    sizes = {name: len(sequence) for name, sequence in genome.items()}
    assert sizes == {"chr1": 150_000, "chr2": 90_000, "chr3": 60_000}
    assert truth["recipient"]["chromosomes"] == [[name, size] for name, size in sizes.items()]
    assert {len(line) for line in lines if not line.startswith(">")} <= {70} | {size % 70 for size in sizes.values()}
    everything = "".join(genome.values())
    assert set(everything) <= set("ACGT")
    assert 0.39 < (everything.count("G") + everything.count("C")) / len(everything) < 0.43


def test_recipient_genes(folder, genomes):
    genome, _ = genomes
    rows = [line.split("\t") for line in (folder / "recipient.gtf").read_text().splitlines()]
    assert all(len(row) == 9 for row in rows)
    genes = [row for row in rows if row[2] == "gene"]
    assert 6 <= len(genes) <= 12
    assert {row[6] for row in genes} <= {"+", "-"}
    assert all(re.fullmatch(r'gene_id "GENE\d{5}"; gene_name "GENE\d{5}";', row[8]) for row in genes)
    for gene in genes:
        gene_id = re.search(r'gene_id "(\w+)"', gene[8])[1]
        mine = [row for row in rows if f'gene_id "{gene_id}"' in row[8]]
        (transcript,) = [row for row in mine if row[2] == "transcript"]
        assert f'transcript_id "{gene_id}.1"' in transcript[8]
        exons = sorted((int(row[3]), int(row[4])) for row in mine if row[2] == "exon")
        assert 2 <= len(exons) <= 8
        assert (int(gene[3]), int(gene[4])) == (exons[0][0], exons[-1][1])
        assert int(gene[3]) >= 1 and int(gene[4]) <= len(genome[gene[0]])
        assert all(end - start + 1 >= 90 for start, end in exons)
        assert all(exons[index + 1][0] - exons[index][1] - 1 >= 300 for index in range(len(exons) - 1))


def test_gene_density_and_strands():
    rng = np.random.default_rng(1)
    recipient = simulate.make_recipient(rng, 2)
    genes = simulate.make_genes(rng, recipient)
    assert 50 <= len(genes) <= 62
    assert {gene["strand"] for gene in genes} == {"+", "-"}
    counts = [len(gene["exons"]) for gene in genes]
    assert min(counts) >= 2 and max(counts) <= 8
    for name in recipient.names:
        spans = sorted((gene["start"], gene["end"]) for gene in genes if gene["chr"] == name)
        assert all(first[1] < second[0] for first, second in zip(spans, spans[1:]))


def test_sites_follow_the_plan(truth, genomes):
    _, donor = genomes
    sites = truth["sites"]
    assert [site["id"] for site in sites] == [1, 2, 3, 4]
    pieces = [(site["donor_start"], site["donor_end"]) for site in sites]
    assert (1, len(donor)) in pieces
    assert any(start == 1 and end < len(donor) for start, end in pieces)
    assert any(end == len(donor) and start > 1 for start, end in pieces)
    assert {site["orientation"] for site in sites} == {"+", "-"}
    for site in sites:
        size = site["donor_end"] - site["donor_start"] + 1
        assert 300 <= size <= 4000 or size == len(donor)
        assert 0 <= site["deleted_bases"] <= 12
        assert 0 <= site["microhomology"] <= min(6, site["deleted_bases"])
        assert site["right_junction"] == site["left_junction"] + 1 + site["deleted_bases"]


def test_sites_are_spread_over_the_samples(truth):
    sites, samples = truth["sites"], [sample["name"] for sample in truth["samples"]]
    present = [sum(site["expected_fragments"][name] > 0 for name in samples) for site in sites]
    assert len(samples) in present and 1 in present and 0 in present
    for site in sites:
        assert set(site["expected_fragments"]) == set(samples)
        assert set(site["expected_fragments"].values()) <= {0, 6, 15, 40, 120}
    for sample in truth["samples"]:
        for site in sites:
            wanted = site["expected_fragments"][sample["name"]]
            assert (sample["chimeric_pairs"][str(site["id"])] > 0) == (wanted > 0)


def test_sites_sit_in_an_intron_an_exon_and_between_genes(folder, truth):
    rows = [line.split("\t") for line in (folder / "recipient.gtf").read_text().splitlines()]
    genes = {row[8]: row for row in rows if row[2] == "gene"}
    contexts = Counter()
    for site in truth["sites"]:
        inside = [row for row in rows if row[2] == "gene" and row[0] == site["chr"]
                  and int(row[3]) <= site["right_junction"] and int(row[4]) >= site["left_junction"]]
        exons = [row for row in rows if row[2] == "exon" and row[0] == site["chr"]
                 and int(row[3]) <= site["left_junction"] and int(row[4]) >= site["right_junction"]]
        context = "exon" if exons else "intron" if inside else "intergenic"
        assert context == site["context"]
        assert len(site["genes"]) == len(inside) == (0 if context == "intergenic" else 1)
        contexts[context] += 1
    assert contexts == {"intron": 1, "exon": 1, "intergenic": 2} and genes


def test_microhomology_matches_the_deleted_bases(truth, genomes):
    genome, donor = genomes
    for site in truth["sites"]:
        size = site["microhomology"]
        if size:
            deleted = genome[site["chr"]][site["right_junction"] - 1 - size:site["right_junction"] - 1]
            assert deleted == insert_of(site, donor)[-size:]


def junction_window(site, side, genomes):
    """Returns the bases around one junction of a site, as they read along the recipient."""
    genome, donor = genomes
    insert, chromosome = insert_of(site, donor), genome[site["chr"]]
    if side == "L":
        return chromosome[site["left_junction"] - FLANK_CHECK:site["left_junction"]] + insert[:FLANK_CHECK]
    start = site["right_junction"] - 1
    return insert[-FLANK_CHECK:] + chromosome[start:start + FLANK_CHECK]


def test_junctions_appear_in_the_reads(truth, genomes, reads, fragments):
    by_name = {}
    for (sample, mate), records in reads.items():
        for name, sequence, _ in records:
            by_name.setdefault(name[1:-2], [None, None])[mate - 1] = sequence
    checked = exact = 0
    for row in fragments:
        if row["kind"] != "split":
            continue
        junction = junction_window(truth["sites"][int(row["site_id"]) - 1], row["junction"], genomes)
        for sequence, offset in zip(by_name[row["qname"]], (int(row["read1_offset"]), int(row["read2_offset"]))):
            if FLANK_CHECK <= offset <= READ_LENGTH - FLANK_CHECK:
                window = sequence[offset - FLANK_CHECK:offset + FLANK_CHECK]
                closest = min(distance(window, junction), distance(window, reverse_complement(junction)))
                assert closest <= 6
                checked, exact = checked + 1, exact + (closest == 0)
    assert checked > 50 and exact >= 0.85 * checked


def place_read(read, local):
    """Returns the start and end of a read on a local sequence, or None if it is not found there."""
    opposite = reverse_complement(local)
    for probe in range(0, len(read) - 20, 20):
        for strand, text in (("+", local), ("-", opposite)):
            found = text.find(read[probe:probe + 20])
            if found >= 0:
                start = found - probe
                start = start if strand == "+" else len(local) - start - len(read)
                return start, start + len(read)
    return None


def test_discordant_pairs_have_one_mate_on_each_side(truth, genomes, reads, fragments):
    genome, donor = genomes
    by_name = {}
    for (sample, mate), records in reads.items():
        for name, sequence, _ in records:
            by_name.setdefault(name[1:-2], [None, None])[mate - 1] = sequence
    straddling = placed = 0
    for row in fragments:
        if row["kind"] != "discordant":
            continue
        site = truth["sites"][int(row["site_id"]) - 1]
        insert, chromosome = insert_of(site, donor), genome[site["chr"]]
        flank = simulate.FLANK
        local = (chromosome[site["left_junction"] - flank:site["left_junction"]] + insert
                 + chromosome[site["right_junction"] - 1:site["right_junction"] - 1 + flank])
        junction = flank if row["junction"] == "L" else flank + len(insert)
        mates = [place_read(sequence, local) for sequence in by_name[row["qname"]]]
        if None not in mates:
            (a, b), (c, d) = sorted(mates)
            placed, straddling = placed + 1, straddling + (b <= junction <= c)
    assert placed > 20 and straddling == placed


def test_a_custom_donor_without_annotation(tmp_path):
    sequence = next(iter(read_fasta(simulate.DONOR).values()))[:1200]
    donor = tmp_path / "short.fa"
    donor.write_text(">short\n" + "\n".join(sequence[at:at + 70] for at in range(0, 1200, 70)) + "\n")
    folder = run(tmp_path / "out", "--donor", str(donor), "--sites", "3", "--samples", "1")
    truth = json.loads((folder / "truth.json").read_text())
    assert truth["donor"] == {"name": "short", "length": 1200}
    assert (folder / "donor.gff").read_bytes() == b""
    pairs = {}
    for mate in (1, 2):
        for name, read, _ in read_fastq(folder / f"sample_01_R{mate}.fastq.gz"):
            pairs.setdefault(name[1:-2], [None, None])[mate - 1] = read
    checked = 0
    for row in read_table(folder / "truth_fragments.tsv.gz"):
        site = truth["sites"][int(row["site_id"]) - 1]
        insert, chromosome = insert_of(site, sequence), read_fasta(folder / "recipient.fa")[site["chr"]]
        flank = simulate.FLANK
        local = (chromosome[site["left_junction"] - flank:site["left_junction"]] + insert
                 + chromosome[site["right_junction"] - 1:site["right_junction"] - 1 + flank])
        junctions = {"L": flank, "R": flank + len(insert)}
        mates = [place_read(read, local) for read in pairs[row["qname"]]]
        length = int(row["fragment_length"])
        if None in mates or length < READ_LENGTH + 20:
            continue
        start, end = min(mates)[0], max(mates, key=lambda mate: mate[1])[1]
        junction, other = junctions[row["junction"]], junctions["R" if row["junction"] == "L" else "L"]
        assert end - start == length
        assert int(row["junction_offset"]) in (junction - start, start + length - junction)
        assert int(row["spans_both"]) == (start + 5 <= other <= end - 5)
        checked += 1
    assert checked > 30


def test_chimeric_pair_offsets_by_hand(monkeypatch):
    monkeypatch.setitem(simulate.WORKER, "read_length", 100)
    job, rows = {"sample": "sample_01", "first_id": 1}, {"chimeric": np.array([4, 2, 9])}
    crossing = {"site": np.array([0, 0, 1]), "right": np.array([False, True, False]),
                "junction": np.array([1100, 1250, 1500]), "other": np.array([1250, 1100, 1700])}
    cuts = (np.array([1000, 1000, 1450]), np.array([300, 300, 120]), np.array([0, 1, 0]))
    assert simulate.crossing_rows(job, rows, crossing, cuts) == [
        ("sample_01", "sample_01.000000005", 1, "L", "discordant", 300, 100, -1, -1, 1),
        ("sample_01", "sample_01.000000003", 1, "R", "split", 300, 50, 50, -1, 1),
        ("sample_01", "sample_01.000000010", 2, "L", "split", 120, 50, 50, 70, 0),
    ]


def test_decoys_copy_the_donor(truth, genomes):
    genome, donor = genomes
    assert len(truth["decoys"]) == 12
    for decoy in truth["decoys"]:
        copy = genome[decoy["chr"]][decoy["start"] - 1:decoy["end"]]
        original = donor[decoy["donor_start"] - 1:decoy["donor_end"]]
        assert 40 <= len(copy) <= 80 and len(copy) == len(original)
        assert distance(copy, original) == decoy["mismatches"] <= 2


def test_repeats_and_low_complexity_tracts(truth, genomes):
    genome, _ = genomes
    families, copies = truth["repeats"]["families"], truth["repeats"]["copies"]
    assert [family["length"] for family in families] == [300, 700, 1500, 3000, 6000]
    assert 0.01 < sum(copy["end"] - copy["start"] + 1 for copy in copies) / 300_000 < 0.08
    big = [copy for copy in copies if copy["end"] - copy["start"] > 1500]
    assert big
    for copy in big:
        consensus = next(family["consensus"] for family in families if family["name"] == copy["family"])
        piece = genome[copy["chr"]][copy["start"] - 1:copy["end"]]
        piece = piece if copy["strand"] == "+" else reverse_complement(piece)
        best = min(distance(piece, consensus[start:start + len(piece)])
                   for start in range(len(consensus) - len(piece) + 1))
        assert abs(best / len(piece) - copy["divergence"]) < 0.03
        assert 0.05 <= copy["divergence"] <= 0.20
    units = set()
    for tract in truth["low_complexity"]["tracts"]:
        piece = genome[tract["chr"]][tract["start"] - 1:tract["end"]]
        assert piece == (tract["unit"] * len(piece))[:len(piece)]
        units.add(tract["unit"])
    assert {"A", "CA"} <= units


def test_counts_in_the_truth_match_the_files(truth, reads, fragments):
    for sample in truth["samples"]:
        name = sample["name"]
        assert sample["pairs"] == PAIRS
        pairs = Counter((one[1], two[1], one[2], two[2]) for one, two in zip(reads[name, 1], reads[name, 2]))
        assert sum(count - 1 for count in pairs.values()) == sample["duplicates"]
        assert 0.06 * PAIRS < sample["duplicates"] < 0.10 * PAIRS
        rows = Counter(row["site_id"] for row in fragments if row["sample"] == name)
        assert dict(rows) == {site: count for site, count in sample["chimeric_pairs"].items() if count}


def test_pairs_are_shuffled(truth, fragments):
    for sample in truth["samples"]:
        numbers = [int(row["qname"].split(".")[1]) for row in fragments if row["sample"] == sample["name"]]
        if len(numbers) > 40:
            assert min(numbers) < 0.25 * PAIRS and max(numbers) > 0.75 * PAIRS


def test_fragment_table(truth, fragments):
    assert fragments
    assert {row["kind"] for row in fragments} == {"split", "discordant"}
    assert {row["junction"] for row in fragments} == {"L", "R"}
    lengths = np.array([int(row["fragment_length"]) for row in fragments])
    assert lengths.min() >= 30 and lengths.max() <= 700 and 270 < lengths.mean() < 330
    for row in fragments:
        length, offset = int(row["fragment_length"]), int(row["junction_offset"])
        assert 5 <= offset <= length - 5
        first, second = int(row["read1_offset"]), int(row["read2_offset"])
        assert first in (-1, offset) and second in (-1, length - offset)
        assert (row["kind"] == "split") == (first >= 0 or second >= 0)
        assert row["spans_both"] in ("0", "1")


def test_qualities_fall_along_the_read(reads):
    records = reads["sample_01", 1] + reads["sample_01", 2]
    scores = np.array([[ord(char) - 33 for char in quality] for _, _, quality in records])
    assert 35 <= scores[:, 0].mean() <= 41
    assert 23 <= np.median(scores[:, -1]) <= 30
    assert 0.015 < (scores[:, -15:].max(axis=1) <= 10).mean() < 0.05
    assert scores.max() <= 41 and scores.min() >= 2


def test_short_fragments_carry_adapter(reads):
    adapters = (simulate.ADAPTERS[0].decode(), simulate.ADAPTERS[1].decode())
    for mate, adapter in ((1, adapters[0]), (2, adapters[1])):
        found = 0
        for _, sequence, _ in reads["sample_01", mate]:
            start = sequence.find(adapter[:13])
            if start >= 0:
                found += 1
                tail = sequence[start:start + len(adapter)]
                assert distance(tail, adapter[:len(tail)]) <= 5
        assert 20 < found < 300


def test_the_same_seed_gives_the_same_files(folder, tmp_path):
    again = run(tmp_path / "again")
    assert decompressed(again) == decompressed(folder)
    first = json.loads((folder / "truth.json").read_text())
    second = json.loads((again / "truth.json").read_text())
    assert first["params"].pop("out_dir") != second["params"].pop("out_dir")
    assert first == second


def test_threads_do_not_change_the_files(folder, tmp_path):
    assert decompressed(run(tmp_path / "threads", "--threads", "2")) == decompressed(folder)


def test_another_seed_gives_other_files(folder, tmp_path):
    other = decompressed(run(tmp_path / "other", "--seed", "8"))
    assert other["sample_01_R1.fastq.gz"] != decompressed(folder)["sample_01_R1.fastq.gz"]


def test_donor_reads_pile_up_toward_the_donor_end(tmp_path):
    run(tmp_path, "--sites", "0", "--donor-fraction", "0.3", "--samples", "1")
    truth = json.loads((tmp_path / "truth.json").read_text())
    donor = next(iter(read_fasta(tmp_path / "donor.fa").values()))
    assert truth["sites"] == [] and read_table(tmp_path / "truth_fragments.tsv.gz") == []
    kmers = {donor[at:at + 20]: at for at in range(len(donor) - 19)}
    kmers.update({reverse_complement(kmer): at for kmer, at in list(kmers.items())})
    places = []
    for _, sequence, _ in read_fastq(tmp_path / "sample_01_R1.fastq.gz"):
        found = [kmers[sequence[at:at + 20]] for at in range(0, 80, 20) if sequence[at:at + 20] in kmers]
        places += found[:1]
    donor_pairs = truth["samples"][0]["donor_only_pairs"]
    assert 0.9 * donor_pairs < len(places) < 1.1 * donor_pairs + 20
    assert np.mean(places) > 0.55 * len(donor)


@pytest.mark.parametrize("option", [["--pairs", "0"], ["--read-length", "10"], ["--samples", "0"],
                                    ["--recipient-mbp", "0.01"], ["--donor-fraction", "0.9"]])
def test_bad_options_are_refused(tmp_path, option):
    with pytest.raises(SystemExit) as error:
        simulate.main([str(tmp_path), *option])
    assert error.value.code == 2
