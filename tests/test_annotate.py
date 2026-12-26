"""Checks how genes are looked up, including chromosome names spelled differently from the genome's."""
from wallaby.annotate import Genes, annotate


def genes():
    return Genes({"1": [(1000, 5000, "TP53")], "MT": [(100, 900, "MT-ND1")]}, {"1": [(1000, 1200, "TP53"), (4800, 5000, "TP53")]})


def test_a_chromosome_is_found_under_any_spelling():
    found = genes()
    assert found.context("chr1", 1100, 1150) == {"genes": ["TP53"], "where": "exon"}
    assert found.context("1", 2000, 2100) == {"genes": ["TP53"], "where": "intron"}
    assert found.context("chrM", 200, 300)["genes"] == ["MT-ND1"]
    assert found.has("chr1") and not found.has("chr2")


def test_loci_on_a_chromosome_the_annotation_lacks_are_reported():
    loci = [{"chr": "chr1", "start": 1100, "stop": 1150, "breakpoints": []}, {"chr": "chr7", "start": 10, "stop": 20, "breakpoints": []}]
    assert annotate(loci, genes()) == {"chr7"}
    assert loci[0]["genes"] == "TP53" and loci[1]["genes"] == ""


def test_gene_models_give_the_exons_of_the_genes_at_a_place():
    found = genes().models("chr1", 1100, 1150)
    assert found == [{"name": "TP53", "start": 1000, "end": 5000, "strand": ".", "exons": [[1000, 1200], [4800, 5000]]}]


def test_between_genes_the_nearest_on_each_side_are_given_within_reach():
    two = Genes({"1": [(1000, 2000, "A", "+"), (9000, 9500, "B", "-"), (900_000, 901_000, "FAR", "+")]}, {})
    found = two.models("chr1", 5000, 5100)
    assert [(each["name"], each["strand"]) for each in found] == [("A", "+"), ("B", "-")]
    assert two.models("chr1", 5000, 5100, flank=1000) == []
    assert two.models("chr9", 1, 2) == []


def test_the_donor_track_keeps_exons_and_ltrs(tmp_path):
    from pathlib import Path
    from wallaby.annotate import read_gene_track
    gff = tmp_path / "donor.gff"
    gff.write_text("##gff-version 3\n"
                   "d\tx\tgene\t10\t90\t.\t+\t.\tID=gene-a;Name=tat\n"
                   "d\tx\tCDS\t10\t30\t.\t+\t0\tID=cds-a;Parent=gene-a;Name=tat\n"
                   "d\tx\tCDS\t70\t90\t.\t+\t1\tID=cds-a;Parent=gene-a;Name=tat\n"
                   "d\tx\tgene\t100\t200\t.\t-\t.\tID=gene-b;Name=env\n"
                   "d\tx\tCDS\t100\t200\t.\t-\t0\tID=cds-b;Parent=gene-b;Name=env\n"
                   "d\tx\tlong_terminal_repeat\t1\t9\t.\t+\t.\tID=ltr-1;Name=R-U5\n")
    track = read_gene_track(Path(gff))
    assert [(each["name"], each["kind"]) for each in track] == [("R-U5", "LTR"), ("tat", "gene"), ("env", "gene")]
    assert track[1]["parts"] == [[10, 30], [70, 90]] and "parts" not in track[2]


def test_the_hiv_annotation_of_the_repo_fits_its_sequence():
    from pathlib import Path
    from wallaby.annotate import read_gene_track
    root = Path(__file__).resolve().parent.parent / "data" / "ref_genomes" / "hiv"
    if not (root / "hiv1.gff").exists() or not (root / "hiv1.fa").exists():
        return
    sequence = "".join(line.strip() for line in open(root / "hiv1.fa") if not line.startswith(">")).upper()
    track = read_gene_track(root / "hiv1.gff")
    assert len(sequence) == 9181 and {each["name"] for each in track} >= {"gag", "pol", "env", "nef", "tat", "rev"}
    for each in track:
        if each["kind"] == "gene" and each["name"] not in ("pol",):
            first = each.get("parts", [[each["start"], each["end"]]])[0][0]
            assert sequence[first - 1:first + 2] == "ATG", each["name"]


def test_models_deduplicate_sort_and_do_not_alias_exons():
    found = Genes(
        {"chr1": [(100, 1000, "G1", "+"), (200, 800, "G2", "-")]},
        {"chr1": [(500, 600, "G1"), (100, 200, "G1"), (500, 600, "G1"), (250, 350, "G2")]},
    )
    first = found.models("chr1", 150, 250)
    assert [m["name"] for m in first] == ["G1", "G2"]
    assert first[0]["exons"] == [[100, 200], [500, 600]]
    assert first[1]["exons"] == [[250, 350]]
    first[0]["exons"][0][0] = 999
    first[0]["exons"].append([700, 800])
    second = found.models("chr1", 150, 250)
    assert second[0]["exons"] == [[100, 200], [500, 600]]


def test_overlapping_handles_nested_long_and_boundary_intervals():
    found = Genes(
        {"chr1": [(10, 1000, "LONG", "+"), (500, 520, "SHORT", "-"), (521, 540, "NEXT", "+")]},
        {"chr1": [(10, 50, "LONG"), (500, 505, "SHORT"), (521, 530, "NEXT")]},
    )
    assert set(found.overlapping("gene", "1", 520, 520)) == {"LONG", "SHORT"}
    assert set(found.overlapping("gene", "chr1", 520, 521)) == {"LONG", "SHORT", "NEXT"}
    assert found.overlapping("gene", "chr1", 1001, 1010) == []
    assert found.overlapping("exon", "chr1", 506, 520) == []
    assert found.overlapping("exon", "chr1", 505, 505) == ["SHORT"]
    assert found.overlapping("gene", "chr9", 10, 20) == []


def test_load_genes_synthesizes_bodies_for_missing_chrom_in_mixed_gtf(tmp_path):
    from wallaby.annotate import load_genes
    gtf = tmp_path / "mixed.gtf"
    gtf.write_text(
        "chr1\tsrc\tgene\t100\t500\t.\t+\t.\tgene_name \"G1\";\n"
        "chr1\tsrc\texon\t100\t200\t.\t+\t.\tgene_name \"G1\";\n"
        "chr2\tsrc\texon\t300\t400\t.\t+\t.\tgene_name \"G2\";\n",
        encoding="utf-8",
    )
    loaded = load_genes(gtf)
    assert loaded.has("chr1") and loaded.has("chr2")
    assert loaded.context("chr2", 320, 350) == {"genes": ["G2"], "where": "exon"}
