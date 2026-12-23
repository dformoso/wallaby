"""Checks how putative insertions are put in order, and what is said about each."""
from wallaby.loci import Calling
from wallaby.rank import donor_junctions, gene_table, hotspots, legend, rank_transfers, tier_of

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
    strong_one = [locus("a", 2, [point(5000, 8, donor=7), point(5005, 6, donor=900, flank="R", orientation="-")], discordant=3, chr="chr2")]
    strong_two = [locus("a", 3, [point(9000, 8, donor=7), point(9005, 6, donor=900, flank="R", orientation="-")], discordant=3, chr="chr3"),
                  locus("b", 4, [point(9000, 8, donor=7), point(9005, 6, donor=900, flank="R", orientation="-")], discordant=3, chr="chr3")]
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


def test_a_join_whose_reads_all_stop_short_on_one_side_is_capped_at_the_third_tier_however_many_reads_there_are():
    """KSHV in a lymphoma line: 2,000 reads at one base, each with the same 23 bases on the human side. Chance, not an insertion."""
    short = {**point(100, 2350, donor=50), "reach": [29, 140]}
    assert tier_of(short, 1, False, CALLING) == 3
    assert tier_of(short, 2, True, CALLING) == 3  # even with both ends found and a pair across
    assert tier_of({**short, "reach": [140, 31]}, 1, False, CALLING) == 3  # or short on the donor's side
    assert tier_of({**short, "reach": [90, 140]}, 1, False, CALLING) == 1  # reads that run well into both genomes are what a junction gives
    assert tier_of(short, 3, False, CALLING) == 1  # three pairs with a mate on each genome do not depend on the overhang
    three = {**point(100, 3, donor=50), "split": 2, "reach": [106, 20]}  # two split fragments and a cut: both ends found, but the donor side never reaches 35
    assert tier_of(three, 0, True, CALLING) == 3 and tier_of({**three, "reach": [106, 80]}, 0, True, CALLING) == 1
    assert tier_of({**point(100, 2, donor=50), "reach": [25, 25]}, 0, False, CALLING) == 3  # two fragments are only possible to begin with
    assert tier_of(point(100, 6, donor=50), 1, False, CALLING) == 1  # a breakpoint made before reach was kept is not judged by it


def test_the_short_overhang_is_said_in_the_cautions():
    short = {**point(100, 40, donor=50), "reach": [27, 120]}
    members = [locus("a", 1, [short])]
    found = rank_transfers([transfer(members, discordant=0)], members, CALLING, 1, "d")[0]
    assert found["tier"] == 3 and "short_overhang" in {each["code"] for each in found["flags"]}
    text = next(each["text"] for each in found["flags"] if each["code"] == "short_overhang")
    assert "27 bases" in text and "35" in text


def test_an_unresolved_place_whose_reads_mostly_could_be_elsewhere_is_only_possible():
    cut = point(100, 40)  # reads that stop at one base, none of them a split read
    sure = [locus("a", 1, [cut], unique=30, fragments=40)]
    unsure = [locus("a", 1, [cut], unique=5, fragments=40)]
    assert rank_transfers([transfer(sure, discordant=10)], sure, CALLING, 1, "d")[0]["tier"] == 2  # ten pairs span it
    assert rank_transfers([transfer(unsure, discordant=10)], unsure, CALLING, 1, "d")[0]["tier"] == 3


def test_the_same_donor_base_joined_to_several_places_is_pointed_out():
    members = [locus("a", number, [point(1000 * number, 6, donor=50)], start=1000 * number, stop=1000 * number + 300) for number in (1, 2, 3)]
    found = rank_transfers([transfer([each], start=each["start"], stop=each["stop"]) for each in members], members, CALLING, 1, "d")
    assert all("shared_donor_end" in {flag["code"] for flag in each["flags"]} for each in found)
    assert all(each["shared_end"] == {"donor": 50, "places": 2} for each in found)
    alone = [locus("a", 1, [point(1000, 6, donor=50)])]
    assert "shared_donor_end" not in {flag["code"] for flag in rank_transfers([transfer(alone)], alone, CALLING, 1, "d")[0]["flags"]}
