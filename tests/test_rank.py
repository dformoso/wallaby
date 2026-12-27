"""Checks how putative insertions are put in order, and what is said about each."""
import re
from pathlib import Path
from types import SimpleNamespace

from wallaby.evidence import Rules
from wallaby.loci import JUNCTION, UNIQUE, Calling, detail
from wallaby.rank import MIN_CLEAR, MIN_MATE, donor_junctions, gene_table, hotspots, legend, rank_transfers, reach_of, real_pairs, short_overhang, tier_of

CALLING = Calling()


def point(position, fragments, donor=None, split=None, flank="L", orientation="+"):
    return {"recipient": position, "flank": flank, "orientation": orientation, "donor_chrom": "d", "donor": donor,
            "reads": fragments, "microhomology": None, "split": fragments if split is None and donor else (split or 0),
            "clipped": 0 if donor else fragments, "fragments": fragments}


def locus(sample, number, points, **more):
    found = {"key": f"{sample}:{number}", "id": number, "sample": sample, "chr": "chr1", "start": 1000, "stop": 1300,
             "reads": 10, "pairs": 6, "fragments": 5, "types": [], "kinds": {}, "split": 3, "discordant": 2, "shared": 0,
             "unique": 5, "score": 8.0, "confidence": "low", "donor": [1, 100], "breakpoints": points, "detail": []}
    found.update(more)
    return found


def transfer(members, **more):
    found = {"chr": "chr1", "start": 1000, "stop": 1300, "samples": sorted({each["sample"] for each in members}),
             "loci": [each["key"] for each in members], "reads": 10, "split": 3, "discordant": 2, "score": 8.0,
             "confidence": "low", "donor": [1, 100], "breakpoint": members[0]["breakpoints"][0] if members[0]["breakpoints"] else None,
             "joins": members[0]["breakpoints"][:4], "genes": "", "where": ""}
    found.update(more)
    return found


def test_tiers_follow_the_evidence():
    assert tier_of(point(100, 6, donor=50), 2, False, CALLING) == 1      # resolved, 6 fragments, a spanning pair
    assert tier_of(point(100, 3, donor=50), 0, True, CALLING) == 1       # resolved, 3 fragments, both ends
    assert tier_of(point(100, 3, donor=50), 0, False, CALLING) == 2
    assert tier_of(point(100, 1, donor=50), 0, False, CALLING) == 4
    assert tier_of(point(100, 1, donor=50), 1, False, CALLING) == 3
    assert tier_of(None, 5, False, CALLING) == 2                          # five pairs span it
    assert tier_of(None, 2, False, CALLING) == 3


def test_a_cut_never_reaches_the_second_tier_without_many_spanning_pairs():
    cut = point(100, 30)  # thirty fragments end at one base, no read runs on into the donor
    assert tier_of(cut, 0, False, CALLING) == 4
    assert tier_of(cut, 1, False, CALLING) == 3
    assert tier_of(cut, 4, False, CALLING) == 3
    assert tier_of(cut, 5, False, CALLING) == 2  # five pairs span it, whatever the cut


def test_the_surest_come_first_and_ties_go_to_the_most_samples():
    weak = [locus("a", 1, [point(100, 1, donor=5)], fragments=1, discordant=0, split=1)]
    strong_one = [locus("a", 2, [point(5000, 8, donor=7), point(5005, 6, donor=900, flank="R", orientation="+")], discordant=3, chr="chr2")]
    strong_two = [locus("a", 3, [point(9000, 8, donor=7), point(9005, 6, donor=900, flank="R", orientation="+")], discordant=3, chr="chr3"),
                  locus("b", 4, [point(9000, 8, donor=7), point(9005, 6, donor=900, flank="R", orientation="+")], discordant=3, chr="chr3")]
    loci = weak + strong_one + strong_two
    transfers = [transfer(weak, chr="chr1", discordant=0), transfer(strong_one, chr="chr2", discordant=3),
                 transfer(strong_two, chr="chr3", discordant=6)]
    ranked = rank_transfers(transfers, loci, CALLING, 2, "hiv")
    assert [each["chr"] for each in ranked] == ["chr3", "chr2", "chr1"]
    assert [each["rank"] for each in ranked] == [1, 2, 3]
    assert [each["tier"] for each in ranked] == [1, 1, 4]
    assert ranked[0]["n_samples"] == 2 and ranked[0]["both_flanks"] and ranked[0]["resolved"]
    assert [each["id"] for each in sorted(ranked, key=lambda each: each["id"])] == [1, 2, 3]  # ids follow the genome
    assert ranked[0]["why"][0] == "8 fragments with a split read join chr3:9,000 to hiv:7"
    assert "seen in 2 of 2 samples" in ranked[0]["why"]
    assert {row["sample"] for row in ranked[0]["by_sample"]} == {"a", "b"}


def test_cautions_say_what_is_missing():
    cut = [locus("a", 1, [point(100, 4)], discordant=3, split=0)]
    one = [locus("a", 2, [point(200, 1, donor=9)], fragments=1, chr="chr2", unique=0)]
    ranked = rank_transfers([transfer(cut, discordant=3, split=0), transfer(one, chr="chr2", discordant=2)], cut + one, CALLING, 1, "hiv")
    flags = {each["chr"]: {flag["code"] for flag in each["flags"]} for each in ranked}
    assert "unresolved" in flags["chr1"]
    assert {"single_fragment", "one_sided", "low_uniqueness"} <= flags["chr2"]


def test_the_same_join_in_two_samples_is_pointed_out():
    members = [locus(name, number, [point(100, 5, donor=40)]) for number, name in enumerate("ab", 1)]
    ranked = rank_transfers([transfer(members)], members, CALLING, 2, "hiv")
    assert "shared_junction" in {flag["code"] for flag in ranked[0]["flags"]}


def test_genes_hotspots_and_donor_positions_are_tabled():
    members = [locus("a", 1, [point(1100, 6, donor=40)]), locus("b", 2, [point(30000, 6, donor=900)], chr="chr1", start=29800, stop=30100)]
    transfers = [transfer(members[:1], genes="BACH2", where="intron"),
                 transfer(members[1:], genes="BACH2, MKL2", where="exon", start=29800, stop=30100)]
    ranked = rank_transfers(transfers, members, CALLING, 2, "hiv")
    table = gene_table(ranked)
    assert table[0]["gene"] == "BACH2" and table[0]["n_samples"] == 2 and table[0]["n_transfers"] == 2
    assert {row["gene"] for row in table} == {"BACH2", "MKL2"}
    gathered = hotspots(ranked)
    assert len(gathered) == 1 and gathered[0]["n_samples"] == 2 and gathered[0]["genes"] == "BACH2, MKL2"
    assert sorted(each["pos"] for each in donor_junctions(ranked)) == [40, 900]


def test_the_legend_has_the_four_tiers_in_words():
    tiers = legend(CALLING)
    assert [each["tier"] for each in tiers] == [1, 2, 3, 4]
    assert all(each["label"] and each["rule"] for each in tiers)
    assert "5 or more separate fragments" in tiers[0]["rule"]


def test_the_headline_counts_the_surest_and_leaves_the_weak_to_the_sentence():
    from wallaby.results import describe

    def entry(tier, chrom, **more):
        return {"tier": tier, "tier_label": {1: "Confirmed", 2: "Probable", 3: "Possible", 4: "Weak"}[tier], "chr": chrom, "samples": ["a"],
                "genes": "", "breakpoint": None, "resolved": False, "discordant": 0, "both_flanks": False, "n_samples": 1,
                "why": ["3 fragments end at chr1:5, but no read runs on into the hiv to say where"], **more}

    samples = [{"name": "a"}, {"name": "b"}]
    headline, sentence = describe([entry(1, "chr1"), entry(3, "chr2"), entry(4, "chr3")], "hiv", "hg38", samples)
    assert headline.startswith("1 putative hiv gene transfer into hg38, in 1 of 2 samples")
    assert "2 more are only possible or weak" in sentence and "top-ranked (confirmed)" in sentence
    assert "3 fragments end at chr1:5" in sentence
    headline, sentence = describe([entry(3, "chr2"), entry(4, "chr3")], "hiv", "hg38", samples)
    assert headline == "No confirmed or probable hiv gene transfers found" and "2 places have weaker evidence" in sentence


def test_study_aware_recurrence_and_vector_downranking():
    # Three clones from ONE study (PRJ1) should rank below two samples from TWO distinct studies (PRJ2, PRJ3),
    # and a lab-vector contig should sort below non-vector calls within the same tier.
    one_study = [locus(f"c{i}", i, [point(1000, 6, donor=50)], chr="chr1") for i in (1, 2, 3)]
    two_studies = [locus("x1", 4, [point(1000, 6, donor=50)], chr="chr2"), locus("y1", 5, [point(1000, 6, donor=50)], chr="chr2")]
    vec = [locus("z1", 6, [point(1000, 6, donor=50)], chr="chr3")]
    t1 = transfer(one_study, chr="chr1", virus="hpv18", discordant=3)
    t2 = transfer(two_studies, chr="chr2", virus="hpv18", discordant=2)
    t3 = transfer(vec, chr="chr3", virus="pUC19", discordant=4)
    contigs = [
        {"name": "hpv18", "label": "HPV18", "kind": "virus", "length": 7857, "genes": [], "info": {}},
        {"name": "pUC19", "label": "pUC19", "kind": "vector", "length": 2686, "genes": [], "info": {}},
    ]
    studies = {"c1": "PRJ1", "c2": "PRJ1", "c3": "PRJ1", "x1": "PRJ2", "y1": "PRJ3", "z1": "PRJ4"}
    ranked = rank_transfers([t1, t2, t3], one_study + two_studies + vec, CALLING, 6, "panel", contigs=contigs, sample_studies=studies)
    assert [r["chr"] for r in ranked] == ["chr2", "chr1", "chr3"]
    assert ranked[0]["n_studies"] == 2
    assert ranked[1]["n_studies"] == 1 and ranked[1]["n_samples"] == 3
    assert ranked[2]["is_vector"] is True
    assert ranked[2]["tier"] == 3 and ranked[2]["held"] == 1
    assert ranked[2]["by_sample"][0]["tier"] == 3
    assert any(f["code"] == "lab_vector" for f in ranked[2]["flags"])


def test_counted_pairs_exact_prevents_truncation():
    mem = [locus("a", 1, [], discordant=10, split=0, counted_pairs_exact=8, detail=[])]
    res = real_pairs(mem)
    assert res["pairs"] == 8 and res["stored"] == 10 and res["total"] == 10


def test_fragments_that_only_end_at_the_base_are_not_called_split_reads():
    members = [locus("a", 1, [{**point(100, 40, donor=7), "split": 9}], discordant=6)]
    ranked = rank_transfers([transfer(members, discordant=6)], members, CALLING, 1, "hpv16")
    assert ranked[0]["why"][0] == "9 fragments with a split read join chr1:100 to hpv16:7; 40 fragments in all end at that base"


def test_a_place_that_chance_could_give_is_not_significant_and_drops_to_the_last_tier():
    members = [locus("a", 1, [point(100, 6, donor=40)], fragments=2)]
    quiet = {"alone": {"a": 10}, "genome": 3.1e9, "reach": 450}
    noisy = {"alone": {"a": 1_000_000}, "genome": 3.1e9, "reach": 450}
    one = rank_transfers([transfer(members)], members, CALLING, 1, "hiv", quiet)[0]
    other = rank_transfers([transfer(members)], members, CALLING, 1, "hiv", noisy)[0]
    assert one["significant"] and one["tier"] <= 2 and one["log10_e"] < -2
    assert not other["significant"] and other["tier"] == 4 and other["by_sample"][0]["tier"] == 4
    assert "could_be_chance" in {flag["code"] for flag in other["flags"]}
    assert "no better than chance" in other["why"][-1]


def test_the_cohort_figures_count_only_the_relevant_insertions():
    from wallaby.results import cohort_summary

    def entry(identifier, tier, samples, where, orientation, genes=""):
        return {"id": identifier, "tier": tier, "samples": samples, "n_samples": len(samples), "where": where, "orientation": orientation,
                "genes": genes}

    transfers = [entry(1, 1, ["a", "b"], "intron", "+", "BACH2"), entry(2, 2, ["a"], "intergenic", "-"), entry(3, 4, ["c"], "exon", "+", "X")]
    tables = {"genes": [{"gene": "BACH2", "n_samples": 2, "transfers": [1]}, {"gene": "X", "n_samples": 2, "transfers": [3]}]}
    found = cohort_summary(transfers, [{"stage": "done"}, {"stage": "done"}, {"stage": "failed"}], tables)
    assert found["samples_with_insertions"] == 2 and found["samples_done"] == 2
    assert found["by_tier"] == {"1": 1, "2": 1, "3": 0, "4": 1}
    assert found["where"] == {"intron": 1, "intergenic": 1} and found["orientation"] == {"+": 1, "-": 1}
    assert found["recurrent_sites"] == 1 and found["recurrent_genes"] == 1 and found["in_gene"] == 1


def test_a_join_whose_reads_all_stop_short_on_one_side_is_capped_at_the_third_tier_however_many_reads_and_pairs_there_are():
    """KSHV in a lymphoma line: 2,000 reads at one base, each with the same 23 bases on the human side. Chance, not an insertion."""
    short = {**point(100, 2350, donor=50), "reach": [29, 140]}
    assert tier_of(short, 1, False, CALLING) == 3
    assert tier_of(short, 2, True, CALLING) == 3  # even with both ends found and a pair across
    assert tier_of({**short, "reach": [140, 31]}, 1, False, CALLING) == 3  # or short on the donor's side
    assert tier_of({**short, "reach": [90, 140]}, 1, False, CALLING) == 1  # reads that run well into both genomes are what a junction gives
    assert tier_of(short, 3, False, CALLING) == 3  # three pairs do not make up for it (they were taken to be independent of it, and are not)
    assert tier_of(short, 5, False, CALLING) == 2  # five pairs are Probable by themselves, never Confirmed through a join that is not read through
    assert tier_of(short, 16, True, CALLING) == 2
    three = {**point(100, 3, donor=50), "split": 2, "reach": [106, 20]}  # two split fragments and a cut: both ends found, but the donor side never reaches 35
    assert tier_of(three, 0, True, CALLING) == 3 and tier_of({**three, "reach": [106, 80]}, 0, True, CALLING) == 1
    assert tier_of({**point(100, 2, donor=50), "reach": [25, 25]}, 0, False, CALLING) == 3  # two fragments are only possible to begin with
    assert tier_of(point(100, 6, donor=50), 1, False, CALLING) == 1  # a breakpoint made before reach was kept is not judged by it
    one = {**point(100, 6, donor=50), "split": 1, "reach": [90, 22]}  # a join with a single split fragment is judged too
    assert tier_of(one, 1, False, CALLING) == 3 and tier_of({**one, "reach": [90, 60]}, 1, False, CALLING) == 1
    assert tier_of(short, 3, False, CALLING, floor=False) == 1  # the rule as it was, from which `held` tells what the floor lowered


def test_the_bases_that_both_genomes_share_at_a_join_do_not_prove_it():
    joined = {**point(100, 6, donor=50), "reach": [90, 40], "microhomology": 3}
    assert tier_of(joined, 1, False, CALLING) == 1
    assert tier_of({**joined, "microhomology": 24}, 1, False, CALLING) == 3  # 40 bases into the donor, 24 of them shared: 16 that only the donor explains
    assert tier_of({**joined, "microhomology": 24, "reach": [90, 60]}, 1, False, CALLING) == 1
    assert tier_of({**joined, "microhomology": -4}, 1, False, CALLING) == 1  # bases that neither genome explains take nothing off
    assert tier_of({**joined, "microhomology": None}, 1, False, CALLING) == 1
    assert reach_of({**joined, "microhomology": 3}) == (40, 37) and reach_of({**joined, "microhomology": -4}) == (40, 40) and reach_of({**joined, "reach": None}) is None


def test_the_legend_says_what_the_checks_ask():
    rules = {each["tier"]: each["rule"] for each in legend(CALLING)}
    assert "5 or more separate fragments" in rules[1]
    assert all("35 or more bases into each genome" in rules[tier] and "twice as many fragments" in rules[tier] for tier in (1, 2))
    assert all("human mate of 30 or more bases at that place" in rules[tier] for tier in (1, 2))  # the pair of the first tier has one as well
    assert all("30 or more of them bases that only that genome explains (not the bases that both genomes share at the join)" in rules[tier] for tier in (1, 2))
    assert all("a sample with fewer than 3 such fragments is not judged" in rules[tier] for tier in (1, 2))
    assert all("a donor mate of 30 or more" in rules[tier] for tier in (1, 2)) and "fails a check" in rules[3]  # a pair counts only with both mates
    assert "35" not in rules[4] and "twice" not in rules[4]


def test_the_table_of_the_tiers_in_the_docs_says_what_the_legend_says():
    docs = (Path(__file__).resolve().parents[1] / "docs" / "results-format.md").read_text(encoding="utf-8")
    table = {int(number): (label, rule) for number, label, rule in re.findall(r"^\| ([1-4]) \| (\w+) \| (.+) \|$", docs, re.M)}
    assert table == {each["tier"]: (each["label"], each["rule"]) for each in legend(CALLING)}


def test_what_a_match_must_be_follows_what_the_engine_asks_of_a_mate():
    assert MIN_MATE == MIN_CLEAR == Rules().min_mapped


def test_the_short_overhang_is_said_in_the_cautions():
    short = {**point(100, 40, donor=50), "reach": [27, 120]}
    members = [locus("a", 1, [short])]
    found = rank_transfers([transfer(members, discordant=0)], members, CALLING, 1, "d")[0]
    assert found["tier"] == 3 and "short_overhang" in {each["code"] for each in found["flags"]}
    assert "one_sided" not in {each["code"] for each in found["flags"]}  # a join that is not read through is no end that was found: only one that is can be the only one
    text = next(each["text"] for each in found["flags"] if each["code"] == "short_overhang")
    assert "27 bases" in text and "35" in text


def test_an_unresolved_place_whose_reads_mostly_could_be_elsewhere_is_only_possible():
    cut = point(100, 40)  # reads that stop at one base, none of them a split read
    sure = [locus("a", 1, [cut], unique=30, fragments=40)]
    unsure = [locus("a", 1, [cut], unique=5, fragments=40)]
    assert rank_transfers([transfer(sure, discordant=10)], sure, CALLING, 1, "d")[0]["tier"] == 2  # ten pairs span it
    lowered = rank_transfers([transfer(unsure, discordant=10)], unsure, CALLING, 1, "d")[0]
    assert lowered["tier"] == 3 and "held" not in lowered  # the rule as it was had it in the third tier too: nothing was held back


def test_the_same_donor_base_joined_to_several_places_is_pointed_out():
    members = [locus("a", number, [point(1000 * number, 6, donor=50)], start=1000 * number, stop=1000 * number + 300) for number in (1, 2, 3)]
    found = rank_transfers([transfer([each], start=each["start"], stop=each["stop"]) for each in members], members, CALLING, 1, "d")
    assert all("shared_donor_end" in {flag["code"] for flag in each["flags"]} for each in found)
    assert all(each["shared_end"] == {"donor": 50, "places": 2} for each in found)
    alone = [locus("a", 1, [point(1000, 6, donor=50)])]
    assert "shared_donor_end" not in {flag["code"] for flag in rank_transfers([transfer(alone)], alone, CALLING, 1, "d")[0]["flags"]}


def pair_row(number, human, donor=(1, 100), flags=2, start=0, kind=0):
    """A stored read pair (a `detail` row) with one mate on each genome: the human mate is `human` = (first base, last base); each pair has places of its own unless `start` is fixed."""
    first = human[0] + number * 7 if start is None else human[0] + start
    return [kind, f"pair{number}", [[first, first + human[1] - human[0], 0, 0, "+"]], [[donor[0] + number * 11, donor[1] + number * 11, 0, 0, "-"]], flags]


def pairs_only(rows, width=300, discordant=None, **more):
    """A place that has only spanning pairs (no join) in one sample, with the reads `rows` stored."""
    members = [locus("a", 1, [], discordant=len(rows) if discordant is None else discordant, split=0, fragments=len(rows), start=1000, stop=1000 + width - 1,
                     detail=rows, **more)]
    return members, transfer(members, discordant=members[0]["discordant"], split=0)


def test_pairs_in_a_place_too_narrow_for_a_mate_do_not_count():
    """Six pairs on one stretch of 21 human bases (a read of the donor that carries 21 bases that match the genome by chance): the mate that makes each a pair lies elsewhere."""
    members, found = pairs_only([], width=21, discordant=6)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 3 and one["held"] == 2 and one["counted_pairs"] == 0
    assert "short_mates" in {each["code"] for each in one["flags"]}
    assert "6 read pairs with one mate on each genome, but none can be shown to count" in one["why"][0]
    assert one["by_sample"][0]["tier"] == 3
    wide, found = pairs_only([], width=300, discordant=6)  # the same pairs in a place of ordinary width, whose reads were not kept: counted as the engine counted them
    two = rank_transfers([found], wide, CALLING, 1, "kshv")[0]
    assert two["tier"] == 2 and "held" not in two and "counted_pairs" not in two


def test_pairs_whose_stored_reads_show_no_human_mate_of_thirty_bases_do_not_count():
    short = [pair_row(number, (1100, 1120)) for number in range(8)]  # 21 bases of the human genome, 100 of the donor
    members, found = pairs_only(short)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 3 and one["held"] == 2 and one["counted_pairs"] == 0
    assert "8 read pairs with one mate on each genome, but none can be shown to count: a pair counts when its stored reads show a human mate of 30 or more bases" in one["why"][0]
    long = [pair_row(number, (1100, 1139)) for number in range(8)]
    members, found = pairs_only(long)
    two = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert two["tier"] == 2 and "held" not in two and "counted_pairs" not in two
    members, found = pairs_only([pair_row(number, (1100, 1139)) for number in range(4)] + short[:4])  # four of eight count: not enough for the second tier
    three = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert three["tier"] == 3 and three["counted_pairs"] == 4 and "only 4 can be shown to count" in three["why"][0]
    members, found = pairs_only([pair_row(number, (1100, 1139)) for number in range(2)], discordant=8)  # the engine counted 8; the 6 that are not stored are not known to fail
    four = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert four["tier"] == 3 and four["counted_pairs"] == 2 and "only 2 can be shown to count (the reads of 2 are stored)" in four["why"][0]


def test_copies_of_one_molecule_count_once():
    copies = [pair_row(number, (1100, 1139), start=0) for number in range(8)]  # eight rows that begin at the same bases on both genomes
    copies = [[kind, f"copy{number}", near, [[far[0][0] - number * 11, far[0][1] - number * 11, 0, 0, "-"]], flags] for number, (kind, _, near, far, flags) in enumerate(copies)]
    members, found = pairs_only(copies)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["counted_pairs"] == 1 and one["tier"] == 3
    members, found = pairs_only([pair_row(number, (1100, 1139), start=None) for number in range(6)])  # six molecules
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 2
    # a molecule begins at the first base of a match on the forward strand and at the last base on the other: copies that were read to other lengths are still one molecule
    ragged = [[0, f"copy{number}", [[1100, 1139 + number, 0, 0, "+"]], [[1 + number, 100, 0, 0, "-"]], 2] for number in range(8)]
    members, found = pairs_only(ragged)
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["counted_pairs"] == 1
    moved = [[0, f"molecule{number}", [[1100 + number, 1139, 0, 0, "+"]], [[1, 100 + number, 0, 0, "-"]], 2] for number in range(6)]  # begin at other bases, so they are six
    members, found = pairs_only(moved)
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 2


def test_a_row_that_is_not_a_uniquely_placed_pair_with_one_mate_on_each_genome_is_no_pair_that_counts():
    rows = [pair_row(number, (1100, 1139), flags=0) for number in range(8)] + [pair_row(number, (1100, 1139), kind=1) for number in range(8)]  # not unique; two mates on the recipient
    members, found = pairs_only(rows, discordant=8)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["counted_pairs"] == 0 and one["tier"] == 3


def test_both_ends_are_found_only_when_each_join_is_proven():
    left, right = {**point(100, 3, donor=50), "reach": [120, 90]}, {**point(130, 3, donor=70, flank="R", orientation="+"), "reach": [90, 22]}
    members = [locus("a", 1, [left, right], discordant=0, fragments=6)]
    one = rank_transfers([transfer(members, discordant=0)], members, CALLING, 1, "hiv")[0]
    assert not one["both_flanks"] and one["tier"] == 2 and "one_sided" in {each["code"] for each in one["flags"]}  # the second end does not count: no read runs 35 bases into the donor there
    assert "held" not in one  # it was Confirmed by the rule before and is Probable now: only a call that is lowered to Possible is held
    members = [locus("a", 1, [left, {**right, "reach": [90, 60]}], discordant=0, fragments=6)]
    two = rank_transfers([transfer(members, discordant=0)], members, CALLING, 1, "hiv")[0]
    assert two["both_flanks"] and two["tier"] == 1


def test_a_shared_stretch_at_the_join_is_said_in_the_cautions():
    joined = {**point(100, 8, donor=50), "reach": [90, 40], "microhomology": 24.0}
    members = [locus("a", 1, [joined], discordant=2)]
    found = rank_transfers([transfer(members, discordant=2)], members, CALLING, 1, "d")[0]
    assert found["tier"] == 3 and found["held"] == 1
    text = next(each["text"] for each in found["flags"] if each["code"] == "short_overhang")
    assert "share 24 bases" in text and "16 bases" in text and "30 or more" in text
    assert "share 24 bases there" in found["why"][0] and "runs 16 bases into the d" in found["why"][0]


def three_samples(strong, fragments=(9, 7, 8), **more):
    """One place seen in three samples with `fragments` of the donor "d" in each, and the reads of the donor that each sample has."""
    members = [locus(name, number, [point(100, 6, donor=50)], viruses={"d": count}, fragments=count, discordant=2, **more)
               for number, (name, count) in enumerate(zip("abc", fragments), 1)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": strong}
    return rank_transfers([transfer(members, virus="d", discordant=6)], members, CALLING, 3, "d", noise)[0]


def test_a_place_that_shows_in_a_sample_without_the_donor_is_only_possible_and_says_which():
    found = three_samples({"a": {"d": 5000}, "b": {"d": 3}, "c": {"d": 400}})  # b has 3 reads of the donor and 7 fragments here: more than twice as many
    assert found["tier"] == 3 and found["held"] == 1
    assert {row["sample"]: row["tier"] for row in found["by_sample"]} == {"a": 1, "b": 3, "c": 1}  # each sample is judged by its own reads of the donor
    assert "donor_absent" in {each["code"] for each in found["flags"]}
    assert any(text.startswith("b has 3 reads that match the d well, yet 7 fragments here match it") for text in found["why"])
    assert not any(text.startswith("unrelated fragments") for text in found["why"])  # the chance model assumes that fragments land at random
    assert three_samples({"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}})["why"][-1].startswith("b has no read that matches the d well")
    for allowed in ({"a": {"d": 5000}, "b": {"d": 4}, "c": {"d": 400}},  # 7 fragments are not more than twice as many as 4 reads
                    {"a": {"d": 5000}, "b": {"d": 30}, "c": {"d": 400}}):
        again = three_samples(allowed)
        assert again["tier"] == 1 and "held" not in again and "donor_absent" not in {each["code"] for each in again["flags"]}


def test_what_is_not_known_of_the_donor_in_a_sample_is_not_held_against_a_place():
    assert three_samples(None)["tier"] == 1  # no reads of the donor were counted
    assert three_samples({"a": {"d": 5000}, "c": {"d": 400}})["tier"] == 1  # none for sample b
    assert three_samples({"a": {"d": 5000}, "b": {"x": 3}, "c": {"d": 400}})["tier"] == 1  # none for this donor sequence in b
    assert three_samples({"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}}, fragments=(9, 2, 8))["tier"] == 1  # two stray fragments are what chance gives
    members = [locus("a", 1, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2)]
    noise = {"alone": {"a": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 0}}}
    assert rank_transfers([transfer(members, discordant=2)], members, CALLING, 1, "d", noise)[0]["tier"] == 1  # a transfer that names no donor sequence has nothing to check


def test_the_order_puts_a_call_that_was_held_back_after_a_possible_one_of_fewer_samples():
    members = [locus(name, number, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2) for number, name in enumerate("abc", 1)]
    members += [locus("a", 9, [point(900, 2, donor=5)], chr="chr2", start=5000, stop=5300, viruses={"d": 2}, discordant=0, fragments=2, split=2)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}}}
    transfers = [transfer(members[:3], virus="d", discordant=6), transfer(members[3:], chr="chr2", start=5000, stop=5300, discordant=0, virus="d")]
    ranked = rank_transfers(transfers, members, CALLING, 3, "d", noise)
    assert [(each["chr"], each["tier"], bool(each.get("held"))) for each in ranked] == [("chr2", 3, False), ("chr1", 3, True)]


# The thresholds of the rule, each held at its edge: one base more or less must change the answer.

def test_a_join_is_read_through_from_35_bases_on_each_side_and_30_of_the_shorter_side_that_only_one_genome_explains():
    def tier(reach, shared=None):
        return tier_of({**point(100, 6, donor=50), "reach": reach, "microhomology": shared}, 1, False, CALLING)

    assert (tier([35, 90]), tier([34, 90])) == (1, 3)  # the recipient side: 35 bases pass, 34 do not
    assert (tier([90, 35]), tier([90, 34])) == (1, 3)  # the donor side
    assert (tier([35, 35], shared=5), tier([35, 35], shared=6)) == (1, 3)  # 5 shared bases leave 30 that only one genome explains, 6 leave 29
    assert (tier([60, 90], shared=30), tier([60, 90], shared=31)) == (1, 3)  # of the shorter side, 30 or 29 bases are left


def test_the_rule_before_the_checks_has_its_edges_where_it_had_them():
    """`short_overhang` is the rule that was in force before 2026-12-25 (two split fragments, hardly a pair across, a side under 35 bases): it tells which calls the checks lowered (`held`)."""
    base = {**point(100, 6, donor=50), "reach": [34, 90]}
    assert short_overhang({**base, "split": 2}, 2) and not short_overhang({**base, "split": 1}, 2)  # two split fragments, not one
    assert short_overhang(base, 2) and not short_overhang(base, 3)  # under 3 pairs across it, not 3
    assert short_overhang(base, 0) and not short_overhang({**base, "reach": [35, 90]}, 0) and not short_overhang({**base, "reach": [90, 35]}, 0)  # 34 bases, not 35, on either side
    assert not short_overhang({**base, "reach": None}, 0)  # a join with no stored reach was never judged by it


def test_the_first_tier_needs_5_fragments_and_a_pair_that_counts_or_3_fragments_and_both_ends():
    assert (tier_of(point(100, 5, donor=50), 1, False, CALLING), tier_of(point(100, 4, donor=50), 1, False, CALLING)) == (1, 2)  # 5 fragments and one pair that counts make it Confirmed, 4 do not
    assert (tier_of(point(100, 3, donor=50), 0, True, CALLING), tier_of(point(100, 2, donor=50), 0, True, CALLING)) == (1, 3)  # 3 fragments and both ends, not 2


def test_the_first_tier_needs_a_pair_that_counts_the_second_needs_five_and_no_count_goes_beyond_the_engines():
    sure = point(100, 6, donor=50)
    assert tier_of(sure, 4, False, CALLING, pairs=1) == 1  # the engine counted 4 pairs, one of them counts
    assert tier_of(sure, 4, False, CALLING, pairs=0) == 2  # none counts: Confirmed needs one
    assert tier_of(sure, 0, False, CALLING) == 2  # no pair at all
    assert tier_of(point(100, 3, donor=50), 0, False, CALLING) == 2 and tier_of(point(100, 2, donor=50), 0, False, CALLING) == 3  # 3 fragments make the second tier, 2 do not
    assert tier_of(None, 5, False, CALLING, pairs=5) == 2 and tier_of(None, 5, False, CALLING, pairs=4) == 3  # 5 pairs that count make the second tier, 4 do not
    assert tier_of(None, 4, False, CALLING, pairs=9) == 3  # more pairs that count than the engine counted are not believed


def test_a_place_of_29_bases_holds_no_mate_of_30_bases_and_one_of_30_bases_may():
    for width, tier in ((29, 3), (30, 2)):
        members, found = pairs_only([], width=width, discordant=6)  # reads that were not kept: a place that is wide enough counts its pairs as the engine did
        assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == tier
        members, found = pairs_only([pair_row(number, (1000, 1000 + width - 1)) for number in range(6)], width=width)  # mates as wide as the place
        one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
        assert one["tier"] == tier and ("counted_pairs" in one) == (tier == 3)


def test_a_pair_counts_from_a_human_mate_of_30_bases_and_from_a_donor_mate_of_30_bases():
    def ranked(human, donor=(1, 100)):
        members, found = pairs_only([pair_row(number, human, donor=donor) for number in range(8)])
        return rank_transfers([found], members, CALLING, 1, "kshv")[0]

    assert ranked((1100, 1129))["tier"] == 2 and ranked((1100, 1128))["tier"] == 3  # 30 bases of the human genome, or 29
    assert ranked((1100, 1139), (1, 30))["tier"] == 2 and ranked((1100, 1139), (1, 29))["tier"] == 3  # and of the donor
    failing = ranked((1100, 1139), (1, 29))
    assert failing["held"] == 2 and failing["counted_pairs"] == 0


def test_a_human_mate_may_lie_up_to_50_bases_outside_the_place_and_no_further():
    def tier(human):  # the place is 1000 to 1299
        members, found = pairs_only([pair_row(number, human) for number in range(8)])
        return rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"]

    assert (tier((1349, 1378)), tier((1350, 1379))) == (2, 3)  # the first base is 50 bases past the end of the place, or 51
    assert (tier((921, 950)), tier((920, 949))) == (2, 3)  # the last base is 50 bases before its start, or 51


def test_a_human_mate_of_30_bases_far_from_the_place_does_not_make_a_pair_of_21_bases_in_the_place_count():
    """The mechanism of the rule: the match of 21 bases that put the pair in this place is chance, and its real mate lies elsewhere."""
    rows = [[0, f"pair{number}", [[1100, 1120, 0, 0, "+"], [6100, 6159, 0, 0, "+"]], [[1 + number * 11, 100 + number * 11, 0, 0, "-"]], 2] for number in range(8)]
    members, found = pairs_only(rows)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 3 and one["held"] == 2 and one["counted_pairs"] == 0


def test_the_pairs_that_count_are_never_more_than_the_engine_counted_in_each_place():
    rows = [pair_row(number, (1100, 1139)) for number in range(6)]
    members = [locus("a", 1, [], discordant=2, split=0, fragments=2, detail=rows), locus("b", 2, [], discordant=5, split=0, fragments=5, detail=rows[:1])]
    assert real_pairs(members) == {"pairs": 3, "stored": 3, "total": 7}  # 2 of the 6 rows that the first place holds, and the 1 of the second
    one = rank_transfers([transfer(members, discordant=7, split=0)], members, CALLING, 2, "kshv")[0]
    assert one["counted_pairs"] == 3 and one["tier"] == 3 and one["held"] == 2


def test_a_stored_row_that_also_carries_a_junction_counts_like_any_other_pair_row():
    """The engine left such a pair out of `discordant` where its junction lies in the place, which a stored row cannot show; leaving the rows out would leave a deep place, whose rows
    are mostly junction rows, with no pair to show at all. The count stays under the engine's own."""
    junction = JUNCTION | UNIQUE
    members, found = pairs_only([pair_row(number, (1100, 1139), flags=junction) for number in range(8)])
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 2 and "counted_pairs" not in one and "held" not in one
    short = [pair_row(number, (1100, 1120)) for number in range(6)]  # six pairs whose human matches are 21 bases, and eight junction rows that are long
    members, found = pairs_only(short + [pair_row(number + 6, (1100, 1139), flags=junction) for number in range(8)], discordant=6)
    assert real_pairs(members)["pairs"] == 6  # the known limit of counting the junction rows: they stand in for pairs, and the engine's own count bounds them


def test_a_sample_is_judged_from_3_fragments_and_fails_above_twice_its_reads_of_the_donor():
    for strong, fragments, tier in (({"d": 0}, (9, 3, 8), 3), ({"d": 0}, (9, 2, 8), 1),  # 3 fragments and no read of the donor fail, 2 are what chance gives
                                    ({"d": 4}, (9, 8, 8), 1), ({"d": 4}, (9, 9, 8), 3)):  # 8 fragments for 4 reads are exactly twice as many, 9 are more
        assert three_samples({"a": {"d": 5000}, "b": strong, "c": {"d": 400}}, fragments=fragments)["tier"] == tier, (strong, fragments)


def test_a_call_that_was_confirmed_by_both_ends_and_has_no_end_proven_remembers_that_it_was_confirmed():
    left, right = {**point(100, 3, donor=50), "reach": [120, 20]}, {**point(130, 3, donor=70, flank="R", orientation="+"), "reach": [90, 22]}
    members = [locus("a", 1, [left, right], discordant=3, fragments=6)]  # three pairs: the rule as it was did not cap a short overhang that so many pairs span
    one = rank_transfers([transfer(members, discordant=3)], members, CALLING, 1, "hiv")[0]
    assert one["tier"] == 3 and one["held"] == 1  # as it was: 3 fragments and both ends found, which is Confirmed
    members = [locus("a", 1, [left, right], discordant=0, fragments=6)]  # with no pair across, the rule as it was capped it at the third tier too: nothing is held back
    assert "held" not in rank_transfers([transfer(members, discordant=0)], members, CALLING, 1, "hiv")[0]
    assert one["why"][0].endswith("no read runs more than 20 bases into the hiv (35 are needed for the join to count as read through)")


def test_the_sample_that_is_named_has_the_widest_gap_and_the_others_are_counted():
    found = three_samples({"a": {"d": 5000}, "b": {"d": 2}, "c": {"d": 0}})  # b has 7 fragments and 2 reads, c has 8 fragments and none
    said = next(text for text in found["why"] if "well, yet" in text)
    assert said.startswith("c has no read that matches the d well, yet 8 fragments here match it (1 other sample too): ")
    flag = next(each["text"] for each in found["flags"] if each["code"] == "donor_absent")
    assert flag.startswith("2 samples have more than twice as many fragments of the donor here as reads that match it well (for example c: 8 fragments, 0 reads).")
    flag = next(each["text"] for each in three_samples({"a": {"d": 5000}, "b": {"d": 1}, "c": {"d": 400}})["flags"] if each["code"] == "donor_absent")
    assert "(for example b: 7 fragments, 1 read)" in flag  # not "1 reads"


def test_the_check_of_the_donor_never_lifts_a_weak_call_or_a_weak_row():
    cut = [locus(name, number, [point(100, 4)], viruses={"d": 9}, fragments=9, discordant=0, split=0) for number, name in enumerate("ab", 1)]
    noise = {"alone": {"a": 10, "b": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}}}
    found = rank_transfers([transfer(cut, virus="d", discordant=0, split=0)], cut, CALLING, 2, "d", noise)[0]
    assert found["tier"] == 4 and "held" not in found  # reads that stop at one base are weak, and b lacking the donor does not make them possible
    assert {row["sample"]: row["tier"] for row in found["by_sample"]} == {"a": 4, "b": 4}


def test_a_call_that_the_check_of_the_donor_did_not_lower_carries_neither_its_sentence_nor_its_flag():
    members = [locus(name, number, [point(100, 2, donor=50)], viruses={"d": 9}, fragments=9, discordant=0, split=2) for number, name in enumerate("ab", 1)]
    noise = {"alone": {"a": 10, "b": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}}}
    found = rank_transfers([transfer(members, virus="d", discordant=0)], members, CALLING, 2, "d", noise)[0]
    assert found["tier"] == 3 and "held" not in found  # two fragments resolve the join: possible with or without the check
    assert "donor_absent" not in {each["code"] for each in found["flags"]} and not any("well, yet" in text for text in found["why"])
    assert {row["sample"]: row["tier"] for row in found["by_sample"]} == {"a": 3, "b": 3}


def test_the_check_of_the_donor_judges_the_donor_of_the_call_only():
    """Documented in docs/results-format.md: the call's donor is the sequence that most fragments of the place match; a sample whose own fragments there are of another sequence
    that it lacks is not judged by it (judging each sample by its own sequence, or the join's, was measured and not adopted)."""
    members = [locus("a", 1, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2),
               locus("b", 2, [point(100, 6, donor=50)], viruses={"x": 7}, fragments=7, discordant=2)]
    noise = {"alone": {"a": 10, "b": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000, "x": 0}, "b": {"d": 400, "x": 0}}}
    found = rank_transfers([transfer(members, virus="d", discordant=4)], members, CALLING, 2, "d", noise)[0]
    assert found["tier"] == 1 and "held" not in found


def test_the_sentence_about_the_join_names_the_donor_of_the_join_and_the_one_about_the_samples_names_the_donor_that_was_checked():
    labels = {"x": "HBV", "y": "HPV16"}
    join = {**point(100, 6, donor=50), "donor_chrom": "y"}  # the join is to one sequence, and most fragments of the place match another
    members = [locus(name, number, [join], viruses={"x": count}, fragments=count, discordant=2) for number, (name, count) in enumerate(zip("abc", (9, 7, 8)), 1)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"x": 5000}, "b": {"x": 3}, "c": {"x": 400}}}
    found = rank_transfers([transfer(members, virus="x", discordant=6)], members, CALLING, 3, "donor", noise, labels)[0]
    assert found["tier"] == 3 and found["held"] == 1
    assert found["why"][0].startswith("6 fragments with a split read join chr1:100 to HPV16:50")
    assert any(text.startswith("b has 3 reads that match the HBV well, yet 7 fragments here match it") for text in found["why"])
    short = {**join, "reach": [120, 22]}  # and the side that is too short is named by the join's sequence as well
    members = [locus("a", 1, [short], discordant=1)]
    assert "no read runs more than 22 bases into the HPV16 (35 are needed" in rank_transfers([transfer(members, virus="x", discordant=1)], members, CALLING, 1, "donor", None, labels)[0]["why"][0]
    cut = [locus("a", 1, [{**point(100, 30), "donor_chrom": None}], viruses={"x": 30}, fragments=30, discordant=10, split=0)]  # a cut names no sequence of its own: the one that most fragments match
    found = rank_transfers([transfer(cut, virus="x", discordant=10, split=0)], cut, CALLING, 1, "donor", None, labels)[0]
    assert found["why"][0] == "30 fragments end at chr1:100, but no read runs on into the HBV to say where"


def test_a_call_that_a_check_lowered_has_no_chance_sentence_and_the_others_have_one():
    quiet = {"alone": {"a": 10}, "genome": 3.1e9, "reach": 450}
    members = [locus("a", 1, [], discordant=6, split=0, fragments=6, start=1000, stop=1020)]  # six pairs in a place of 21 bases
    lowered = rank_transfers([transfer(members, discordant=6, split=0)], members, CALLING, 1, "kshv", quiet)[0]
    assert lowered["held"] == 2 and "short_mates" in {each["code"] for each in lowered["flags"]}
    assert not any(text.startswith("unrelated fragments") for text in lowered["why"]) and "log10_e" in lowered and "chance" in lowered
    members = [locus("a", 1, [], discordant=6, split=0, fragments=6, start=1000, stop=1299)]  # the same pairs in a place that can hold their mates, reads not kept
    ordinary = rank_transfers([transfer(members, discordant=6, split=0)], members, CALLING, 1, "kshv", quiet)[0]
    assert ordinary["tier"] == 2 and "held" not in ordinary and ordinary["why"][-1].startswith("unrelated fragments would pile up like this")


def test_ranking_the_same_transfers_again_leaves_no_marker_of_the_first_ranking():
    members = [locus(name, number, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2) for number, name in enumerate("abc", 1)]
    found = [transfer(members, virus="d", discordant=6)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}}}
    first = rank_transfers(found, members, CALLING, 3, "d", noise)[0]
    assert first["tier"] == 3 and first["held"] == 1
    noise["strong"]["b"]["d"] = 30  # the sample that lacked the donor has reads of it now
    again = rank_transfers(found, members, CALLING, 3, "d", noise)[0]
    assert again is first and again["tier"] == 1 and "held" not in again
    members, found = pairs_only([pair_row(number, (1100, 1120)) for number in range(8)])
    first = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert first["counted_pairs"] == 0 and first["held"] == 2
    members[0]["detail"] = [pair_row(number, (1100, 1139)) for number in range(8)]  # the reads of the place are better this time
    again = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert again["tier"] == 2 and "counted_pairs" not in again and "held" not in again
    three = [locus("a", number, [point(1000 * number, 6, donor=50)], start=1000 * number, stop=1000 * number + 300) for number in (1, 2, 3)]
    found = [transfer([each], start=each["start"], stop=each["stop"]) for each in three]
    assert all("shared_end" in each for each in rank_transfers(found, three, CALLING, 1, "d"))
    assert "shared_end" not in rank_transfers(found[:1], three, CALLING, 1, "d")[0]  # one place only now joins that donor base


def test_rows_that_are_not_laid_out_as_loci_stores_them_are_not_looked_at_and_do_not_stop_the_run():
    short = [pair_row(number, (1100, 1120)) for number in range(8)]  # eight pairs whose human matches are 21 bases: none counts
    good = pair_row(8, (1100, 1139))
    broken = {"a row of four items": good[:4], "a row of six items": [*good, 0], "no flags": [*good[:4], None], "a part of four numbers": [0, "p", [[1100, 1139, 0, 0]], good[3], 2],
              "a part that is not a list": [0, "p", [None], good[3], 2], "letters for bases": [0, "p", [["a", "b", 0, 0, "+"]], good[3], 2], "no row": None, "text": "text"}
    for what, row in broken.items():
        members, found = pairs_only([*short, row], discordant=9)  # the engine counted 9 pairs
        one = rank_transfers([found], members, CALLING, 1, "kshv")[0]  # it must not raise
        assert one["tier"] == 2 and "held" not in one and "counted_pairs" not in one, what  # the place counts as the engine counted it
        assert one["by_sample"][0]["tier"] == 2, what
    members, found = pairs_only(short, discordant=9)
    members[0]["detail"] = 5  # reads that are not a list of rows
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 2
    members, found = pairs_only([*short, good], discordant=9)  # the same place with every row as it should be: it is the malformed row that makes the difference
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 3


def test_a_breakpoint_whose_reach_or_microhomology_is_not_made_of_numbers_is_not_judged_by_it():
    for reach, shared in (([123, None], None), (["a", 90], None), ([90, 90], "x"), ("ab", None), (5, None), ([None, None], 3), ([20], None), ([], None), ([20, 90, 90], None)):  # and a reach of fewer or more than two numbers
        joined = {**point(100, 6, donor=50), "reach": reach, "microhomology": shared}
        assert tier_of(joined, 1, False, CALLING) == 1 and tier_of(joined, 1, False, CALLING, floor=False) == 1, (reach, shared)  # as before reach was kept
        assert not short_overhang(joined, 0), (reach, shared)
        members = [locus("a", 1, [joined], discordant=1)]
        found = rank_transfers([transfer(members, discordant=1)], members, CALLING, 1, "d")[0]  # it must not raise
        assert found["tier"] == 1 and "short_overhang" not in {each["code"] for each in found["flags"]}, (reach, shared)


def test_the_rows_that_loci_stores_are_the_rows_that_the_ranking_reads_back():
    """`loci.detail` writes what `rank.real_pairs` reads. If one changed its layout without the other, rows would not be read and pairs would count as the engine counted them."""
    assert (JUNCTION, UNIQUE) == (1, 2)  # what docs/results-format.md says of the flags

    def match(chrom, first, last, strand="+"):
        return SimpleNamespace(chrom=chrom, start=first, end=last, before=0, after=0, strand=strand)

    def pairs(human, junctions=()):
        return [SimpleNamespace(name=f"p{each}", kind="1Md_1Mr", junctions=list(junctions), unique=True, recipient=((match("chr1", 1100, 1099 + human),), ()),
                                donor=((), (match("d", 1 + each * 11, 100 + each * 11, "-"),))) for each in range(8)]

    for human, tier in ((40, 2), (21, 3)):  # 40 bases of the human genome count, 21 do not
        rows = detail(pairs(human), "chr1", CALLING)
        assert all(row[4] == UNIQUE and len(row) == 5 and len(row[2][0]) == 5 for row in rows)
        members, found = pairs_only(rows)
        assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == tier, human
    assert all(row[4] == JUNCTION | UNIQUE for row in detail(pairs(40, junctions=[object()]), "chr1", CALLING))


def test_vector_split_vote_and_breakpoint_attribution():
    from wallaby.repeats import Repeats
    contigs = [
        {"name": "Tn3", "label": "Tn3", "kind": "bacterial_te", "length": 4957, "genes": [], "info": {}},
        {"name": "pUC19", "label": "pUC19", "kind": "vector", "length": 2686, "genes": [], "info": {}},
        {"name": "pT2_SB", "label": "pT2_SB", "kind": "vector", "length": 6800, "genes": [], "info": {}},
        {"name": "pBluescript", "label": "pBluescript", "kind": "vector", "length": 2961, "genes": [], "info": {}},
        {"name": "hpv18", "label": "HPV18", "kind": "virus", "length": 7857, "genes": [], "info": {}},
    ]
    repeats = Repeats({"chr2": [(141277400, 141277600, "LINE/L1:L1PA16")]})
    # Case 1 (#425 pattern): Tn3 wins plurality (5) but homologous plasmids hold 11/16 and breakpoint is on pT2_SB
    bp_vec = {**point(141277476, 6, donor=6455, flank="R", orientation="-"), "donor_chrom": "pT2_SB", "reach": [99, 110]}
    v_map = {"Tn3": 5, "pUC19": 4, "pT2_SB": 3, "pBluescript": 4}
    m1 = [locus("s1", 1, [bp_vec], chr="chr2", start=141277476, stop=141278064, fragments=14, unique=14, discordant=8, viruses=v_map)]
    t1 = transfer(m1, chr="chr2", start=141277476, stop=141278064, virus="Tn3", viruses=dict(v_map), discordant=8)
    # Case 2: Split-vote without resolved breakpoint -> re-attributed to highest-vote vector (pUC19)
    v_map2 = {"Tn3": 5, "pUC19": 4, "pT2_SB": 3, "pBluescript": 2}
    m2 = [locus("s1", 2, [], chr="chr3", start=1000, stop=1300, fragments=14, unique=14, split=0, discordant=6, viruses=v_map2)]
    t2 = transfer(m2, chr="chr3", start=1000, stop=1300, virus="Tn3", viruses=dict(v_map2), split=0, discordant=6)
    # Case 3 (condition d): vector_risk internal break (Tn3 at 2500) + 1 vector vote -> re-attributed to pUC19
    bp_tn3 = {**point(2000, 6, donor=2500), "donor_chrom": "Tn3", "reach": [90, 90]}
    v_map3 = {"Tn3": 6, "pUC19": 1}
    m3 = [locus("s1", 3, [bp_tn3], chr="chr4", start=1900, stop=2200, fragments=7, unique=7, discordant=2, viruses=v_map3)]
    t3 = transfer(m3, chr="chr4", start=1900, stop=2200, virus="Tn3", viruses=dict(v_map3), discordant=2)
    # Case 4: Genuine virus with 1 stray vector read and viral breakpoint -> NOT flagged as vector
    bp_hpv = {**point(3000, 6, donor=1200), "donor_chrom": "hpv18", "reach": [90, 90]}
    v_map4 = {"hpv18": 10, "pUC19": 1}
    m4 = [locus("s1", 4, [bp_hpv], chr="chr5", start=2900, stop=3200, fragments=11, unique=11, discordant=3, viruses=v_map4)]
    t4 = transfer(m4, chr="chr5", start=2900, stop=3200, virus="hpv18", viruses=dict(v_map4), discordant=3)
    # Case 5 (decision #8): Tn3 internal break even with 0 vector votes -> capped with lab_vector, virus kept as Tn3
    bp_tn3_only = {**point(4000, 6, donor=2500), "donor_chrom": "Tn3", "reach": [90, 90]}
    v_map5 = {"Tn3": 6}
    m5 = [locus("s1", 5, [bp_tn3_only], chr="chr6", start=3900, stop=4200, fragments=6, unique=6, discordant=2, viruses=v_map5)]
    t5 = transfer(m5, chr="chr6", start=3900, stop=4200, virus="Tn3", viruses=dict(v_map5), discordant=2)
    # Case 6 (#7 item 6): single split read (split==1) on vector contig does not hijack dominant viral locus
    bp_stray = {**point(5000, 1, donor=40), "donor_chrom": "pUC19", "reach": [90, 90]}
    v_map6 = {"hpv18": 10, "pUC19": 1}
    m6 = [locus("s1", 6, [bp_stray], chr="chr7", start=4900, stop=5200, fragments=11, unique=11, split=1, discordant=0, viruses=v_map6)]
    t6 = transfer(m6, chr="chr7", start=4900, stop=5200, virus="hpv18", viruses=dict(v_map6), split=1, discordant=0)

    ranked = rank_transfers([t1, t2, t3, t4, t5, t6], m1 + m2 + m3 + m4 + m5 + m6, CALLING, 1, "panel", contigs=contigs, repeats=repeats)
    by_chr = {r["chr"]: r for r in ranked}
    assert by_chr["chr2"]["virus"] == "pT2_SB" and by_chr["chr2"]["virus"] in by_chr["chr2"]["viruses"]
    assert by_chr["chr2"]["is_vector"] is True and by_chr["chr2"]["tier"] == 3 and by_chr["chr2"]["held"] == 1
    assert by_chr["chr2"]["by_sample"][0]["tier"] == 3
    assert by_chr["chr2"]["te_fingerprint"]["verdict"] == "lab_vector"
    assert "lab_vector" in {f["code"] for f in by_chr["chr2"]["flags"]}
    assert "known_human_te_site" not in {f["code"] for f in by_chr["chr2"]["flags"]}

    assert by_chr["chr3"]["virus"] == "pUC19" and by_chr["chr3"]["is_vector"] is True
    assert by_chr["chr3"]["tier"] == 3 and by_chr["chr3"]["held"] == 2

    assert by_chr["chr4"]["virus"] == "pUC19" and by_chr["chr4"]["is_vector"] is True
    assert by_chr["chr4"]["tier"] == 3 and by_chr["chr4"]["held"] == 1

    assert by_chr["chr5"]["virus"] == "hpv18" and not by_chr["chr5"].get("is_vector")
    assert by_chr["chr5"]["tier"] == 1 and "held" not in by_chr["chr5"]

    assert by_chr["chr6"]["virus"] == "Tn3" and by_chr["chr6"]["virus"] in by_chr["chr6"]["viruses"]
    assert by_chr["chr6"]["is_vector"] is True and by_chr["chr6"]["tier"] == 3 and by_chr["chr6"]["held"] == 1
    assert any(f["code"] == "lab_vector" and "Internal break" in f["text"] for f in by_chr["chr6"]["flags"])

    assert by_chr["chr7"]["virus"] == "hpv18" and not by_chr["chr7"].get("is_vector")

    # Idempotent when ranked again
    again = rank_transfers(ranked, m1 + m2 + m3 + m4 + m5 + m6, CALLING, 1, "panel", contigs=contigs, repeats=repeats)
    assert [(r["chr"], r["virus"], r["tier"], r.get("held")) for r in again] == [(r["chr"], r["virus"], r["tier"], r.get("held")) for r in ranked]


def test_artifact_gate_caps_controls_mitochondrial_unplaced_low_uniqueness_and_shared_te():
    from wallaby.repeats import Repeats
    contigs = [
        {"name": "hpv18", "label": "HPV18", "kind": "virus", "length": 7857, "genes": [], "info": {}},
        {"name": "P_dmel", "label": "P element", "kind": "control", "length": 2907, "genes": [], "info": {}},
        {"name": "IS630", "label": "IS630", "kind": "shared_te", "length": 1153, "genes": [], "info": {}},
    ]
    repeats = Repeats({"chr7": [(1000, 1500, "DNA/TcMar:Tigger1")]})
    bp = point(1100, 6, donor=50)

    def one(chrom, virus="hpv18", unique=6, fragments=6, idx=1):
        m = [locus("a", idx, [bp], chr=chrom, unique=unique, fragments=fragments, discordant=2)]
        return rank_transfers([transfer(m, chr=chrom, virus=virus, discordant=2)], m, CALLING, 1, "panel", contigs=contigs, repeats=repeats)[0]

    # Negative control
    ctrl = one("chr1", virus="P_dmel")
    assert ctrl["tier"] == 3 and ctrl["held"] == 1 and ctrl["by_sample"][0]["tier"] == 3
    assert "negative_control" in {f["code"] for f in ctrl["flags"]}
    # Mitochondrial
    for chrom in ("chrM", "MT", "chrm"):
        mito = one(chrom)
        assert mito["tier"] == 3 and mito["held"] == 1 and mito["by_sample"][0]["tier"] == 3, chrom
        assert "mitochondrial" in {f["code"] for f in mito["flags"]}, chrom
    # Unplaced / random / alt / fix / decoy / EBV / HLA / GL / KI
    for chrom in ("chrUn_GL000214v1", "chrUn_KI270752v1", "chr14_GL000225v1_random", "chr6_GL000251v2_alt", "chr1_KN196472v1_fix", "chrEBV", "hs37d5", "HLA-A*01:01", "GL000220.1", "KI270752.1", "chr1_decoy"):
        unp = one(chrom)
        assert unp["tier"] == 3 and unp["held"] == 1 and unp["by_sample"][0]["tier"] == 3, chrom
        assert "unplaced_contig" in {f["code"] for f in unp["flags"]}, chrom
    # Resolved low_uniqueness repeat pile-up (now capped AND held!)
    low_u = one("chr4", unique=2, fragments=20)
    assert low_u["resolved"] is True and low_u["tier"] == 3 and low_u["held"] == 1 and low_u["by_sample"][0]["tier"] == 3
    assert "low_uniqueness" in {f["code"] for f in low_u["flags"]}
    # shared_te inside known human RepeatMasker TE vs outside
    ste_in = one("chr7", virus="IS630")
    assert ste_in["tier"] == 3 and ste_in["held"] == 1 and ste_in["by_sample"][0]["tier"] == 3
    assert "known_human_te_site" in {f["code"] for f in ste_in["flags"]}
    ste_out = one("chr8", virus="IS630")
    assert ste_out["tier"] == 1 and "held" not in ste_out and ste_out.get("outside_known_human_te") is True


def test_strand_bias_flag_only_emitted_when_both_flanks_found():
    biased = {"strand_biased": True, "strand_bias_p": 0.0001}
    one_side = [locus("a", 1, [point(100, 6, donor=50)], discordant=3, diversity=biased)]
    two_sides = [locus("a", 2, [point(100, 6, donor=50, flank="L"), point(105, 5, donor=500, flank="R")], discordant=3, diversity=biased)]
    r1 = rank_transfers([transfer(one_side, discordant=3)], one_side, CALLING, 1, "hpv18")[0]
    r2 = rank_transfers([transfer(two_sides, discordant=3)], two_sides, CALLING, 1, "hpv18")[0]
    assert not r1["both_flanks"] and "strand_bias" not in {f["code"] for f in r1["flags"]}
    assert r2["both_flanks"] and "strand_bias" in {f["code"] for f in r2["flags"]}


def test_multi_contig_detail_and_stray_hit_filtering_and_read_part_validation():
    import pytest
    from wallaby.loci import read_part

    def seg(chrom, first, last, strand="+", primary=True):
        return SimpleNamespace(chrom=chrom, start=first, end=last, before=0, after=0, strand=strand, primary=primary)

    # Multi-contig locus: donor parts get 6th element chrom; recipient parts stay 5 elements; stray <30 bp distant non-primary recipient hit filtered
    multi_pairs = [
        SimpleNamespace(name=f"p{i}", kind="1Md_1Mr", junctions=[], unique=True,
                        recipient=((seg("chr2", 1100, 1149), seg("chr2", 240_559_781, 240_559_800, primary=False)), ()),
                        donor=((), (seg("pT2_SB" if i % 2 == 0 else "pUC19", 10 + i * 11, 109 + i * 11, "-"),)))
        for i in range(6)
    ]
    rows = detail(multi_pairs, "chr2", CALLING, start=1000, stop=1400)
    assert all(len(row[2]) == 1 and len(row[2][0]) == 5 for row in rows)  # distant 20 bp non-primary recipient hit removed
    assert all(len(row[3][0]) == 6 for row in rows)
    assert [row[3][0][5] for row in rows[:2]] == ["pT2_SB", "pUC19"]
    # real_pairs & rank_transfers read 6-element donor parts cleanly
    members, found = pairs_only(rows)
    ranked = rank_transfers([found], members, CALLING, 1, "panel")[0]
    assert ranked["tier"] == 2 and "counted_pairs" not in ranked

    # Single-contig locus keeps donor parts 5 elements
    single_pairs = [
        SimpleNamespace(name="s0", kind="1Md_1Mr", junctions=[], unique=True,
                        recipient=((seg("chr2", 1100, 1149),), ()), donor=((), (seg("pT2_SB", 10, 109, "-"),)))
    ]
    srows = detail(single_pairs, "chr2", CALLING, start=1000, stop=1400)
    assert len(srows[0][3][0]) == 5

    # read_part accepts 5 or 6, rejects malformed inputs
    assert read_part([10, 50, 0, 0, "+"]) == (10, 50, "+")
    assert read_part([10, 50, 0, 0, "-", "pT2_SB"]) == (10, 50, "-")
    for bad in ([10, 50, 0, 0], [10, 50, 0, 0, "+", "d", "extra"], None, "abcde"):
        with pytest.raises(ValueError):
            read_part(bad)
    with pytest.raises(TypeError):
        read_part(["a", "b", 0, 0, "+"])


def test_masked_patch_sandwich_and_both_flanks_guards_and_pool_breakpoints_by_donor_chrom():
    from wallaby.loci import pool_breakpoints

    # Masked-patch sandwich (#10088 pattern): L=47446408 > R=47446368, start=47446368, stop=47446408, discordant=0
    j_l = {**point(47446408, 4, donor=3261, flank="L", orientation="+"), "donor_chrom": "IAP_MIA14", "reach": [41, 87]}
    j_r = {**point(47446368, 4, donor=3236, flank="R", orientation="+"), "donor_chrom": "IAP_MIA14", "reach": [41, 52]}
    m_sand = [locus("s1", 1, [j_l, j_r], chr="chr12", start=47446368, stop=47446408, fragments=8, unique=7, split=8, discordant=0)]
    t_sand = transfer(m_sand, chr="chr12", start=47446368, stop=47446408, virus="IAP_MIA14", discordant=0)
    r_sand = rank_transfers([t_sand], m_sand, CALLING, 1, "panel")[0]
    assert not r_sand["both_flanks"] and r_sand["masked_patch"] is True
    assert r_sand["tier"] == 3 and r_sand["held"] == 1 and r_sand["by_sample"][0]["tier"] == 3
    assert "masked_patch" in {f["code"] for f in r_sand["flags"]}

    # Genuine two-sided TSD integration (L > R by 5 bp, real flanking host reads -> NOT a sandwich)
    m_real = [locus("s1", 2, [j_l, j_r], chr="chr12", start=47446000, stop=47446800, fragments=8, unique=8, split=8, discordant=0)]
    t_real = transfer(m_real, chr="chr12", start=47446000, stop=47446800, virus="IAP_MIA14", discordant=0)
    r_real = rank_transfers([t_real], m_real, CALLING, 1, "panel")[0]
    assert r_real["both_flanks"] is True and not r_real.get("masked_patch") and r_real["tier"] == 1

    # Mismatched donor_chrom on L vs R does not count as both_flanks
    j_diff_l = {**point(1100, 3, donor=50, flank="L"), "donor_chrom": "v1", "reach": [90, 90]}
    j_diff_r = {**point(1105, 3, donor=50, flank="R"), "donor_chrom": "v2", "reach": [90, 90]}
    m_diff = [locus("s1", 3, [j_diff_l, j_diff_r], start=900, stop=1400, discordant=0)]
    r_diff = rank_transfers([transfer(m_diff, start=900, stop=1400, discordant=0)], m_diff, CALLING, 1, "panel")[0]
    assert not r_diff["both_flanks"] and r_diff["tier"] == 2

    # pool_breakpoints keeps distinct donor_chrom separate even at identical recipient coords
    p1 = {**point(1000, 4, donor=10, flank="L", orientation="+"), "donor_chrom": "Ty3"}
    p2 = {**point(1001, 3, donor=20, flank="L", orientation="+"), "donor_chrom": "KSHV"}
    pooled = pool_breakpoints([{"breakpoints": [p1]}, {"breakpoints": [p2]}], tolerance=3)
    assert len(pooled) == 2 and {p["donor_chrom"] for p in pooled} == {"Ty3", "KSHV"}


def test_clipped_mates_demotes_unresolved_double_clipped_island_and_keeps_genuine_pairs():
    from wallaby.loci import summarize

    def row(idx, near_parts, far_parts=None, flags=UNIQUE):
        return [0, f"r{idx}", near_parts, far_parts or [[10, 109, 0, 0, "+"]], flags]

    # Case 1 (#3246 ISNme4 pattern): unresolved with counted_pairs_exact=29, double-clipped human parts in detail
    double_rows = [row(i, [[1000, 1029, 30, 91, "+"]]) for i in range(6)]
    m_clip = [locus("s1", 1, [], chr="chr5", start=2976225, stop=2976256, fragments=29, unique=29, split=0, discordant=29, detail=double_rows)]
    m_clip[0]["counted_pairs_exact"] = 29
    t_clip = transfer(m_clip, chr="chr5", start=2976225, stop=2976256, virus="ISNme4", discordant=29, split=0)
    r_clip = rank_transfers([t_clip], m_clip, CALLING, 1, "panel")[0]
    assert r_clip["tier"] == 3 and r_clip["held"] == 2 and r_clip["clipped_mates"] is True
    assert r_clip["by_sample"][0]["tier"] == 3
    assert "clipped_mates" in {f["code"] for f in r_clip["flags"]}
    # Idempotent on re-rank
    r_clip2 = rank_transfers([r_clip], m_clip, CALLING, 1, "panel")[0]
    assert r_clip2["tier"] == 3 and r_clip2["held"] == 2 and r_clip2["clipped_mates"] is True

    # Case 2: unresolved genuine pairs (unclipped or single-end clipped) stay Tier 2
    ok_rows = [row(i, [[1000 + i * 20, 1049 + i * 20, 0, 0 if i % 2 == 0 else 100, "+"]]) for i in range(6)]
    m_ok = [locus("s1", 2, [], chr="chr19", start=1000, stop=1300, fragments=6, unique=6, split=0, discordant=6, detail=ok_rows)]
    t_ok = transfer(m_ok, chr="chr19", start=1000, stop=1300, virus="HIV-1", discordant=6, split=0)
    r_ok = rank_transfers([t_ok], m_ok, CALLING, 1, "panel")[0]
    assert r_ok["tier"] == 2 and "clipped_mates" not in r_ok and "held" not in r_ok

    # Case 3: resolved insertion with split reads stays Tier 1 even if detail pairs are double-clipped
    bp = point(1100, 6, donor=50)
    m_res = [locus("s1", 3, [bp], chr="chr1", start=900, stop=1400, fragments=8, unique=8, split=6, discordant=2, detail=double_rows)]
    t_res = transfer(m_res, chr="chr1", start=900, stop=1400, virus="HIV-1", discordant=2, split=6)
    r_res = rank_transfers([t_res], m_res, CALLING, 1, "panel")[0]
    assert r_res["tier"] == 1 and "clipped_mates" not in r_res and "held" not in r_res

    # Case 4: loci.summarize() exact_pairs excludes double-clipped human segments while keeping unclipped/single-end clipped mates
    def seg(chrom, start, end, before=0, after=0, strand="+", primary=True):
        return SimpleNamespace(chrom=chrom, start=start, end=end, before=before, after=after, strand=strand, primary=primary, mapq=60, length=end - start + 1)

    ev = [
        SimpleNamespace(name="dbl", fragment="dbl", kind="1Md_1Mr", unique=True, junctions=[], baseq_mean=30.0, mismatch_rate=0.0,
                        recipient=((seg("chr5", 1000, 1029, before=30, after=91),), ()), donor=((), (seg("ISNme4", 10, 109),))),
        SimpleNamespace(name="one_end", fragment="one_end", kind="1Md_1Mr", unique=True, junctions=[], baseq_mean=30.0, mismatch_rate=0.0,
                        recipient=((seg("chr5", 1000, 1049, before=0, after=100),), ()), donor=((), (seg("ISNme4", 20, 119),))),
        SimpleNamespace(name="clean", fragment="clean", kind="1Md_1Mr", unique=True, junctions=[], baseq_mean=30.0, mismatch_rate=0.0,
                        recipient=((seg("chr5", 1000, 1149, before=0, after=0),), ()), donor=((), (seg("ISNme4", 30, 129),))),
    ]
    loc = summarize("chr5", 1000, 1149, [0, 1, 2], ev, CALLING)
    assert loc["discordant"] == 3 and loc["counted_pairs_exact"] == 2


def test_publication_proven_assembled_caps_kitome_vs_flora_and_mmej():
    # 1. Publication-grade Proven badge on T1 (requires long-read span >= 2 + PCR or cis Hi-C; trans-only Hi-C does not upgrade)
    bp = {**point(1000, 6, donor=50), "reach": [70, 70], "microhomology": 2}
    m1 = [locus("s1", 1, [bp], chr="chr1", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=1)]
    t_trans = transfer(m1, chr="chr1", virus="HIV-1", split=6, discordant=1, meth={"n_span": 3, "n_simplex_q20": 2, "n_duplex": 1, "host_pct": 70.0, "ins_pct": 65.0, "n_cpg": 20, "ok": True, "cgi_masked": False}, hic={"cis_confirmed": False, "trans_contacts": 10})
    r_trans = rank_transfers([t_trans], m1, CALLING, 1, "panel")[0]
    assert r_trans["tier"] == 1 and "grade" not in r_trans

    t_proven = transfer(m1, chr="chr1", virus="HIV-1", split=6, discordant=1, meth={"n_span": 2, "n_simplex_q20": 2, "n_duplex": 0, "host_pct": None, "ins_pct": None, "n_cpg": 0, "ok": None, "cgi_masked": True}, clonal_pcr_confirmed=True)
    r_proven = rank_transfers([t_proven], m1, CALLING, 1, "panel")[0]
    assert r_proven["tier"] == 1 and r_proven["grade"] == "publication_proven"

    # 2. Assembled contigs: supported caps at T2; unsupported caps at T3
    t_asm_ok = transfer(m1, chr="chr1", virus="IS26", split=6, discordant=0, source="assembled",
                        assembly={"consensus_ok": True, "classification": {"status": "known_match"}})
    m_both = [locus("s1", 2, [bp, {**point(1004, 5, donor=500, flank="R", orientation="+"), "reach": [70, 70]}], chr="chr1", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=0)]
    t_asm_ok["loci"] = ["s1:2"]
    t_asm_ok["joins"] = m_both[0]["breakpoints"]
    r_asm_ok = rank_transfers([t_asm_ok], m_both, CALLING, 1, "panel")[0]
    assert r_asm_ok["tier"] == 2 and "contig_unverified" not in r_asm_ok

    t_asm_bad = transfer(m1, chr="chr1", virus="assembled_unknown", split=6, discordant=0, source="assembled",
                         assembly={"consensus_ok": True, "classification": {"status": "novel_or_unclassified"}})
    r_asm_bad = rank_transfers([t_asm_bad], m1, CALLING, 1, "panel")[0]
    assert r_asm_bad["tier"] == 3 and r_asm_bad["contig_unverified"] is True

    # 3. MMEJ: |mh| = 15 survives as T1; |mh| = 24 caps at T3 in rank_transfers (tier_of unchanged)
    bp_mmej = {**point(1000, 6, donor=50), "reach": [80, 80], "microhomology": 15}
    m_mmej = [locus("s1", 3, [bp_mmej], chr="chr2", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=1)]
    r_mmej = rank_transfers([transfer(m_mmej, chr="chr2", split=6, discordant=1)], m_mmej, CALLING, 1, "panel")[0]
    assert r_mmej["tier"] == 1 and "long_homology_cap" not in r_mmej

    bp_long = {**point(1000, 6, donor=50), "reach": [90, 90], "microhomology": 24}
    m_long = [locus("s1", 4, [bp_long], chr="chr3", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=1)]
    r_long = rank_transfers([transfer(m_long, chr="chr3", split=6, discordant=1)], m_long, CALLING, 1, "panel")[0]
    assert r_long["tier"] == 3 and r_long["long_homology_cap"] is True

    # 4. Unexpected kitome >= 0.5% demotes to T4; expected flora stays T1 with flora_chimera_risk flag
    contigs = [{"name": "ISFn1", "label": "ISFn1", "kind": "bacterial_te", "length": 1200, "info": {"Organism": "Fusobacterium nucleatum"}}]
    rep = {"checked": 1000, "k": 21, "species": {"oral_flora": {"reads": 10, "checked": 1000, "fraction": 0.01, "risk": "high"}}}
    r_kit = rank_transfers([transfer(m1, chr="chr4", virus="ISFn1", split=6, discordant=1)], m1, CALLING, 1, "panel",
                           contigs=contigs, sample_reports={"s1": rep}, sample_meta={"s1": {"tissue": "whole blood"}})[0]
    assert r_kit["tier"] == 4 and r_kit["kitome_demoted"] == 4
    r_flora = rank_transfers([transfer(m1, chr="chr4", virus="ISFn1", split=6, discordant=1)], m1, CALLING, 1, "panel",
                             contigs=contigs, sample_reports={"s1": rep}, sample_meta={"s1": {"tissue": "saliva"}})[0]
    assert r_flora["tier"] == 1 and "flora_chimera_risk" in {f["code"] for f in r_flora["flags"]}

    # 5. chrM sets compartment="mitochondrial" while staying tier=3
    r_mito = rank_transfers([transfer(m1, chr="chrM", virus="HIV-1", split=6, discordant=1)], m1, CALLING, 1, "panel")[0]
    assert r_mito["tier"] == 3 and r_mito["compartment"] == "mitochondrial"


def test_round2_rank_and_loci_regressions():
    from wallaby.loci import dedup_sample_counts, merge_samples, pool_breakpoints
    from wallaby.rank import has_both_flanks

    # [C1] Negative deletion microhomology does not trigger long_homology_cap
    bp_neg = {**point(1000, 6, donor=50), "reach": [90, 90], "microhomology": -24}
    m_neg = [locus("s1", 1, [bp_neg], chr="chr1", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=1)]
    r_neg = rank_transfers([transfer(m_neg, chr="chr1", split=6, discordant=1)], m_neg, CALLING, 1, "panel")[0]
    assert r_neg["tier"] == 1 and "long_homology_cap" not in r_neg

    # [C2] per_sample pools/sorts points before best_join (strong split beats earlier weak cut)
    weak_cut = point(1000, 2, donor=None, split=0)
    strong_sp = {**point(1050, 8, donor=25, split=8), "reach": [70, 70]}
    l1 = locus("s1", 1, [weak_cut], chr="chr1", start=900, stop=1050, fragments=2, split=0, discordant=0, score=2.0)
    l2 = locus("s1", 2, [strong_sp], chr="chr1", start=1000, stop=1200, fragments=8, split=8, discordant=1, score=8.0)
    t_ps = transfer([l1, l2], chr="chr1", split=8, discordant=1, breakpoint=strong_sp, joins=[strong_sp, weak_cut])
    r_ps = rank_transfers([t_ps], [l1, l2], CALLING, 1, "panel")[0]
    assert r_ps["by_sample"][0]["breakpoint"]["donor"] == 25 and r_ps["by_sample"][0]["tier"] == 1

    # [C3 + C11] has_both_flanks rejects opposite orientations for both proven and resolved checks
    l_p = {**point(1000, 5, donor=10, flank="L", orientation="+"), "reach": [60, 60]}
    r_m = {**point(1010, 5, donor=90, flank="R", orientation="-"), "reach": [60, 60]}
    assert has_both_flanks([l_p, r_m], 900, 1200) is False
    assert has_both_flanks([l_p, r_m], 900, 1200, check=lambda p: p.get("donor") is not None) is False

    # [C4] shared_junction includes donor_chrom (different donor contigs do not collide)
    pa = {**point(1000, 6, donor=50), "donor_chrom": "D1", "reach": [70, 70]}
    pb = {**point(1000, 6, donor=50), "donor_chrom": "D2", "reach": [70, 70]}
    la = locus("s1", 1, [pa], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=1)
    lb = locus("s2", 2, [pb], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=1)
    t_diff = transfer([la, lb], chr="chr1", virus="D1", split=12, discordant=2, breakpoint=pa, joins=[pa, pb])
    r_diff = rank_transfers([t_diff], [la, lb], CALLING, 2, "panel")[0]
    assert "shared_junction" not in {f["code"] for f in r_diff["flags"]}

    # [C5] pool_breakpoints keeps paired reach+microhomology from single best entry, never componentwise max
    u1 = {**point(1000, 4, donor=50), "reach": [41, 20], "microhomology": 0}
    u2 = {**point(1001, 4, donor=50), "reach": [22, 40], "microhomology": 2}
    pooled = pool_breakpoints([{"breakpoints": [u1]}, {"breakpoints": [u2]}], tolerance=3)[0]
    assert pooled["reach"] in ([41, 20], [22, 40]) and min(pooled["reach"]) < 35

    # [C6] dedup_sample_counts + merge_samples subtract same-sample bridging reads shared across detail
    shared_row = [0, "R_BRIDGE", [[950, 1000, 0, 0, "+"]], [[10, 60, 0, 0, "+"]], UNIQUE]
    d1 = locus("s1", 1, [strong_sp], chr="chr1", start=900, stop=1050, reads=3, fragments=3, split=0, discordant=3, unique=3, detail=[shared_row])
    d2 = locus("s1", 2, [strong_sp], chr="chr1", start=1380, stop=1500, reads=2, fragments=2, split=0, discordant=2, unique=2, detail=[shared_row])
    assert dedup_sample_counts([d1, d2])["discordant"] == 4
    merged = merge_samples([d1, d2], CALLING)[0]
    assert merged["reads"] == 4 and merged["discordant"] == 4

    # [C7] chimera_dup requires reads > 4*frags and frags >= 2 and starts == 1 on the SAME member
    m_ok1 = locus("s1", 1, [strong_sp], chr="chr1", start=900, stop=1200, reads=100, fragments=20, split=8, discordant=2, unique=20, diversity={"distinct_human_starts": 10})
    m_ok2 = locus("s2", 2, [strong_sp], chr="chr1", start=900, stop=1200, reads=2, fragments=1, split=1, discordant=0, unique=1, diversity={"distinct_human_starts": 1})
    r_cd_ok = rank_transfers([transfer([m_ok1, m_ok2], chr="chr1", reads=102, split=9, discordant=2, breakpoint=strong_sp, joins=[strong_sp])], [m_ok1, m_ok2], CALLING, 2, "panel")[0]
    assert r_cd_ok["tier"] == 1 and "chimera_dup" not in r_cd_ok
    m_bad = locus("s1", 3, [strong_sp], chr="chr2", start=900, stop=1200, reads=40, fragments=3, split=3, discordant=0, unique=3, diversity={"distinct_human_starts": 1})
    r_cd_bad = rank_transfers([transfer([m_bad], chr="chr2", reads=40, split=3, discordant=0, breakpoint=strong_sp, joins=[strong_sp])], [m_bad], CALLING, 1, "panel")[0]
    assert r_cd_bad["tier"] == 3 and r_cd_bad.get("chimera_dup") is True and "chimera_dup" in {f["code"] for f in r_cd_bad["flags"]}

    # [C8] kitome_joins counts distinct unexpected-kitome samples (not transfer len(samples))
    contigs = [{"name": "ISFn1", "label": "ISFn1", "kind": "bacterial_te", "length": 1200, "info": {"Organism": "Fusobacterium nucleatum"}}]
    rep_low = {"checked": 1000, "k": 21, "species": {"oral_flora": {"reads": 1, "checked": 1000, "fraction": 0.001, "risk": "moderate"}}}
    rep_clean = {"checked": 1000, "k": 21, "species": {}}
    ka = locus("s1", 1, [strong_sp], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=1)
    kb = locus("s2", 2, [strong_sp], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=1)
    t_k = transfer([ka, kb], chr="chr1", virus="ISFn1", split=12, discordant=2, breakpoint=strong_sp, joins=[strong_sp])
    r_k = rank_transfers([t_k], [ka, kb], CALLING, 2, "panel", contigs=contigs, sample_reports={"s1": rep_low, "s2": rep_clean}, sample_meta={"s1": {"tissue": "whole blood"}, "s2": {"tissue": "whole blood"}})[0]
    assert r_k["kitome_demoted"] == 3 and r_k["tier"] == 3

    # [C6 rework] rank_transfers uses deduped fragments/unique for contig_unverified and low_uniq
    b1 = [0, "BR1", [[950, 1000, 0, 0, "+"]], [[10, 60, 0, 0, "+"]], UNIQUE]
    b2 = [0, "BR2", [[952, 1002, 0, 0, "+"]], [[12, 62, 0, 0, "+"]], UNIQUE]
    bp_l = {**point(1000, 3, donor=10, flank="L", orientation="+"), "reach": [70, 70]}
    bp_r = {**point(1004, 3, donor=90, flank="R", orientation="+"), "reach": [70, 70]}
    a1 = locus("s1", 10, [bp_l], chr="chr5", start=900, stop=1050, reads=3, fragments=3, split=3, discordant=0, unique=3, detail=[b1, b2])
    a2 = locus("s1", 11, [bp_r], chr="chr5", start=1380, stop=1500, reads=3, fragments=3, split=3, discordant=0, unique=3, detail=[b1, b2])
    t_asm = transfer([a1, a2], chr="chr5", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r], source="assembled",
                     assembly={"consensus_ok": True, "classification": {"status": "known_match"}})
    r_asm = rank_transfers([t_asm], [a1, a2], CALLING, 1, "panel")[0]
    assert r_asm["fragments"] == 4 and r_asm.get("contig_unverified") is True and r_asm["tier"] == 3
    # low_uniq uses deduped unique (2 - 2 = 0 of 4) and emits low_uniqueness in warn()
    u1 = locus("s1", 12, [bp_l], chr="chr6", start=900, stop=1050, reads=3, fragments=3, split=3, discordant=0, unique=2, detail=[b1, b2])
    u2 = locus("s1", 13, [bp_r], chr="chr6", start=1380, stop=1500, reads=3, fragments=3, split=3, discordant=0, unique=1, detail=[b1, b2])
    r_lu = rank_transfers([transfer([u1, u2], chr="chr6", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])], [u1, u2], CALLING, 1, "panel")[0]
    assert r_lu["fragments"] == 4 and r_lu["tier"] == 3 and "low_uniqueness" in {f["code"] for f in r_lu["flags"]}


def test_prefix_stripped_vector_sentinel_and_mmseqs_assembled_tier_gate():
    contigs = [{"name": "gnl|uv|NGB00847.1:1-64", "label": "TruSeq", "kind": "vector", "length": 64}]
    bp_l = {**point(1000, 4, donor=10, flank="L", orientation="+"), "reach": [70, 70]}
    bp_r = {**point(1004, 4, donor=90, flank="R", orientation="+"), "reach": [70, 70]}
    m_vec = [locus("s1", 1, [bp_l, bp_r], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=0)]

    # V3| UniVec adapter strips prefix to match screen_v3 vector kind -> is_vector, lab_vector, T3 cap
    t_uv = transfer(m_vec, chr="chr1", virus="V3|gnl|uv|NGB00847.1:1-64", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])
    r_uv = rank_transfers([t_uv], m_vec, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_uv["is_vector"] is True and r_uv["tier"] == 3
    assert "lab_vector" in {f["code"] for f in r_uv["flags"]}

    # SENTINEL_yeast -> control (negative_control, T3); SENTINEL_vector -> vector (lab_vector, T3)
    t_sy = transfer(m_vec, chr="chr2", virus="SENTINEL_yeast|NC_001224.1", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])
    r_sy = rank_transfers([t_sy], m_vec, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_sy["is_control"] is True and r_sy["tier"] == 3
    assert "negative_control" in {f["code"] for f in r_sy["flags"]}

    t_sv = transfer(m_vec, chr="chr3", virus="SENTINEL_vector|V1", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])
    r_sv = rank_transfers([t_sv], m_vec, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_sv["is_vector"] is True and r_sv["tier"] == 3

    # Counts-only weak MMseqs2 assembled call caps at T3; strong MMseqs2 or long-read span passes to T2
    t_weak_mm = transfer(
        m_vec, chr="chr4", virus="VIRAL|NC_001", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r],
        source="assembled",
        assembly={"consensus_ok": True, "low_complexity": False, "classification": {"status": "known_match", "source": "mmseqs2", "hits": 42, "bits": 63.0, "evalue": 1e-8}},
    )
    r_weak_mm = rank_transfers([t_weak_mm], m_vec, CALLING, 1, "panel")[0]
    assert r_weak_mm["tier"] == 3 and r_weak_mm["contig_unverified"] is True

    t_strong_mm = transfer(
        m_vec, chr="chr5", virus="VIRAL|NC_002", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r],
        source="assembled",
        assembly={"consensus_ok": True, "low_complexity": False, "classification": {"status": "known_match", "source": "mmseqs2", "hits": 62, "bits": 95.0, "evalue": 1e-18}},
    )
    r_strong_mm = rank_transfers([t_strong_mm], m_vec, CALLING, 1, "panel")[0]
    assert r_strong_mm["tier"] == 2 and "contig_unverified" not in r_strong_mm

    t_lr_mm = transfer(
        m_vec, chr="chr6", virus="VIRAL|NC_003", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r],
        source="assembled", meth={"n_span": 2, "n_simplex_q20": 2, "n_duplex": 0},
        assembly={"consensus_ok": True, "low_complexity": False, "classification": {"status": "known_match", "source": "mmseqs2", "hits": 42, "bits": 63.0, "evalue": 1e-8}},
    )
    r_lr_mm = rank_transfers([t_lr_mm], m_vec, CALLING, 1, "panel")[0]
    assert r_lr_mm["tier"] <= 2 and "contig_unverified" not in r_lr_mm
