"""Checks how putative insertions are put in order, and what is said about each."""
import re
from pathlib import Path
from types import SimpleNamespace

from wallaby.evidence import Rules
from wallaby.loci import JUNCTION, UNIQUE, Calling, detail
from wallaby.rank import MIN_CLEAR, MIN_MATE, _proof_flags, donor_junctions, ev_grade_of, eval_disp, gene_table, hotspots, legacy_tier, legend, rank_transfers, reach_of, real_pairs

CALLING = Calling()


def tier_of(point, discordant, both, calling, pairs=None, floor=True, canonical_scar=False,
            is_assembled=False, contig_unverified=False, lr_rep=False, lr_1mol=False,
            hard_blocked=False, significant=True):
    """Test helper evaluating V4 `ev_grade_of` + `eval_disp` + `legacy_tier` parity."""
    bp_fr = point["fragments"] if point else 0
    bp_sp = point.get("split", 0) if point else 0
    ep = discordant if (pairs is None or not floor) else min(pairs, discordant)
    g, _, _ = ev_grade_of(point, bp_fr, bp_sp, ep, both, calling,
                          canonical_scar=canonical_scar, is_assembled=is_assembled,
                          contig_unverified=contig_unverified, lr_rep=lr_rep, lr_1mol=lr_1mol)
    if not floor:
        return {"P1": 1, "P2": 2, "P3": 3}.get(g, 4)
    flags = {
        "within_chance": not significant,
        **_proof_flags(point, discordant, pairs, calling, lr_any=bool(lr_rep or lr_1mol)),
    }
    if hard_blocked:
        return 5
    d, rs = eval_disp(g, flags)
    return legacy_tier(g, d, rs)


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
    # Tier 1 · Complete: both_flanks_2 + >=3 frags + >=1 pair + canonical_scar (or lr_rep)
    assert tier_of(point(100, 3, donor=50), 1, True, CALLING, canonical_scar=True) == 1
    assert tier_of(point(100, 3, donor=50), 0, True, CALLING, canonical_scar=True) == 3  # needs >=1 pair!
    assert tier_of(None, 0, False, CALLING, lr_rep=True) == 1
    # Tier 2 · Strong: both_flanks_2 + >=3 frags + >=1 pair (no scar), or >=5 frags (>=2 split) + >=2 pairs, or lr_1mol
    assert tier_of(point(100, 6, donor=50), 2, False, CALLING) == 2      # resolved, 6 frags, >=2 pairs
    assert tier_of(point(100, 6, donor=50), 1, False, CALLING) == 3      # 1-sided with only 1 pair -> Tier 3
    assert tier_of(point(100, 3, donor=50), 1, True, CALLING) == 2       # both flanks, >=1 pair, no canonical_scar
    assert tier_of(None, 0, False, CALLING, lr_1mol=True) == 2
    # Tier 3 · Moderate: >=3 frags (>=2 split) only, or >=5 pairs only, or verified assembled
    assert tier_of(point(100, 3, donor=50), 0, False, CALLING) == 3
    assert tier_of(None, 5, False, CALLING) == 3                          # five pairs span it
    assert tier_of(None, 0, False, CALLING, is_assembled=True) == 3
    # Tier 4 · Low: clean call with <3 frags & <5 pairs
    assert tier_of(point(100, 1, donor=50), 0, False, CALLING) == 4
    assert tier_of(point(100, 1, donor=50), 1, False, CALLING) == 4
    assert tier_of(None, 2, False, CALLING) == 4
    # Tier 5 · Blocked: hard_blocked or proof_failed
    assert tier_of(point(100, 6, donor=50), 2, False, CALLING, hard_blocked=True) == 5


def test_a_cut_never_reaches_the_second_tier_without_many_spanning_pairs():
    cut = point(100, 30)  # thirty fragments end at one base, no read runs on into the donor
    assert tier_of(cut, 0, False, CALLING) == 4
    assert tier_of(cut, 1, False, CALLING) == 4
    assert tier_of(cut, 4, False, CALLING) == 4
    assert tier_of(cut, 5, False, CALLING) == 3  # five pairs span it -> Tier 3 Moderate (never Tier 1-2!)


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
    assert [each["tier"] for each in ranked] == [1, 1, 4]  # dual-end NHEJ break-capture upgrades clean strong calls to P1b (T1)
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


def test_the_legend_has_the_five_mece_tiers_in_words():
    tiers = legend(CALLING)
    assert [each["tier"] for each in tiers] == [1, 2, 3, 4, 5]
    assert [each["label"] for each in tiers] == [
        "Tier 1 · Complete", "Tier 2 · Strong", "Tier 3 · Moderate", "Tier 4 · Low", "Tier 5 · Blocked"
    ]
    assert all(each["label"] and each["rule"] for each in tiers)
    assert "TSD" in tiers[0]["rule"] and "long reads" in tiers[0]["rule"]


def test_the_headline_counts_the_surest_and_leaves_the_weak_to_the_sentence():
    from wallaby.results import describe

    labels = {1: "Tier 1 · Complete", 2: "Tier 2 · Strong", 3: "Tier 3 · Moderate", 4: "Tier 4 · Low", 5: "Tier 5 · Blocked"}

    def entry(tier, chrom, **more):
        return {"tier": tier, "tier_label": labels[tier], "chr": chrom, "samples": ["a"],
                "genes": "", "breakpoint": None, "resolved": False, "discordant": 0, "both_flanks": False, "n_samples": 1,
                "why": ["3 fragments end at chr1:5, but no read runs on into the hiv to say where"], **more}

    samples = [{"name": "a"}, {"name": "b"}]
    headline, sentence = describe([entry(1, "chr1"), entry(3, "chr2"), entry(5, "chr3")], "hiv", "hg38", samples)
    assert headline.startswith("1 putative hiv gene transfer into hg38, in 1 of 2 samples")
    assert "1 moderate or low and 1 blocked more" in sentence and "top-ranked (tier 1 · complete)" in sentence
    assert "3 fragments end at chr1:5" in sentence
    headline, sentence = describe([entry(3, "chr2"), entry(4, "chr3")], "hiv", "hg38", samples)
    assert headline == "No Tier 1–2 hiv gene transfers found" and "2 places have lower-tier or blocked evidence" in sentence


def test_study_aware_recurrence_and_vector_downranking():
    # Three clones from ONE study (PRJ1) should rank below two samples from TWO distinct studies (PRJ2, PRJ3),
    # and a lab-vector contig is quarantined into Tier 5 · Blocked.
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
    assert ranked[0]["n_studies"] == 2 and ranked[0]["tier"] == 2
    assert ranked[1]["n_studies"] == 1 and ranked[1]["n_samples"] == 3 and ranked[1]["tier"] == 2
    assert ranked[2]["is_vector"] is True
    assert ranked[2]["tier"] == 5 and ranked[2]["held"] == 2
    assert ranked[2]["by_sample"][0]["tier"] == 5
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
    assert found["by_tier"] == {"1": 1, "2": 1, "3": 0, "4": 1, "5": 0}
    assert found["where"] == {"intron": 1, "intergenic": 1} and found["orientation"] == {"+": 1, "-": 1}
    assert found["recurrent_sites"] == 1 and found["recurrent_genes"] == 1 and found["in_gene"] == 1


def test_a_join_whose_reads_all_stop_short_on_one_side_fails_proof_unless_five_pairs_span_it():
    """KSHV in a lymphoma line: 2,000 reads at one base, each with the same 23 bases on the human side -> Tier 5 Blocked (<5 pairs); monotonic Tier 3 at >=5 pairs."""
    short = {**point(100, 2350, donor=50), "reach": [29, 140]}
    assert tier_of(short, 2, False, CALLING) == 5
    assert tier_of(short, 2, True, CALLING) == 5  # even with both ends found and <5 pairs
    assert tier_of({**short, "reach": [140, 31]}, 2, False, CALLING) == 5  # or short on the donor's side
    assert tier_of({**short, "reach": [90, 140]}, 2, False, CALLING) == 2  # reads that run well into both genomes reach Tier 2
    assert tier_of(short, 3, False, CALLING) == 5  # <5 pairs -> Tier 5 Blocked
    assert tier_of(short, 5, False, CALLING) == 3  # monotonicity: >=5 counted pairs stay Tier 3 Moderate (never demoted to Tier 5!)
    assert tier_of(short, 16, True, CALLING) == 3
    three = {**point(100, 3, donor=50), "split": 2, "reach": [106, 20]}  # donor side never reaches 35 -> Tier 5 Blocked
    assert tier_of(three, 1, True, CALLING) == 5 and tier_of({**three, "reach": [106, 80]}, 1, True, CALLING) == 2
    assert tier_of({**point(100, 2, donor=50), "reach": [25, 25]}, 0, False, CALLING) == 5  # short overhang <5 pairs -> Tier 5 Blocked
    assert tier_of(point(100, 6, donor=50), 2, False, CALLING) == 2  # breakpoint without stored reach is not judged by it
    one = {**point(100, 6, donor=50), "split": 1, "reach": [90, 22]}  # single split fragment with short overhang -> Tier 5
    assert tier_of(one, 2, False, CALLING) == 5 and tier_of({**one, "reach": [90, 60]}, 2, False, CALLING) == 4  # split=1 < 2 -> Tier 4
    assert tier_of(short, 3, False, CALLING, floor=False) == 4  # V4 ev_grade_of requires proven_35 even without disposition gates


def test_the_bases_that_both_genomes_share_at_a_join_do_not_prove_it():
    joined = {**point(100, 6, donor=50), "reach": [90, 40], "microhomology": 3}
    assert tier_of(joined, 2, False, CALLING) == 2
    assert tier_of({**joined, "microhomology": 24}, 2, False, CALLING) == 5  # 40 bases into donor, 24 shared -> 16 clear < 30 -> Tier 5 Blocked
    assert tier_of({**joined, "microhomology": 24, "reach": [90, 60]}, 2, False, CALLING) == 2
    assert tier_of({**joined, "microhomology": -4}, 2, False, CALLING) == 2  # bases neither genome explains take nothing off
    assert tier_of({**joined, "microhomology": None}, 2, False, CALLING) == 2
    assert reach_of({**joined, "microhomology": 3}) == (40, 37) and reach_of({**joined, "microhomology": -4}) == (40, 40) and reach_of({**joined, "reach": None}) is None


def test_the_legend_says_what_the_checks_ask():
    rules = {each["tier"]: each["rule"] for each in legend(CALLING)}
    assert set(rules) == {1, 2, 3, 4, 5}
    assert "TSD" in rules[1] and "≥2 split each" in rules[1]
    assert "≥5 junction frags (≥2 split) + ≥2 pairs" in rules[2] and "1-mol verified" in rules[2]
    assert "≥3 junction frags (≥2 split)" in rules[3] and "≥5 pairs" in rules[3]
    assert "Clean biological call" in rules[4]
    assert "NUMT" in rules[5] and "proof floor" in rules[5]


def test_what_a_match_must_be_follows_what_the_engine_asks_of_a_mate():
    assert MIN_MATE == MIN_CLEAR == Rules().min_mapped


def test_the_short_overhang_is_said_in_the_cautions():
    short = {**point(100, 40, donor=50), "reach": [27, 120]}
    members = [locus("a", 1, [short])]
    found = rank_transfers([transfer(members, discordant=0)], members, CALLING, 1, "d")[0]
    assert found["tier"] == 5 and "short_overhang" in {each["code"] for each in found["flags"]}
    assert "one_sided" not in {each["code"] for each in found["flags"]}  # a join that is not read through is no end that was found: only one that is can be the only one
    text = next(each["text"] for each in found["flags"] if each["code"] == "short_overhang")
    assert "27 bases" in text and "35" in text


def test_an_unresolved_place_whose_reads_mostly_could_be_elsewhere_is_blocked():
    cut = point(100, 40)  # reads that stop at one base, none of them a split read
    sure = [locus("a", 1, [cut], unique=30, fragments=40)]
    unsure = [locus("a", 1, [cut], unique=5, fragments=40)]
    assert rank_transfers([transfer(sure, discordant=10)], sure, CALLING, 1, "d")[0]["tier"] == 3  # ten pairs span it -> Tier 3 Moderate
    lowered = rank_transfers([transfer(unsure, discordant=10)], unsure, CALLING, 1, "d")[0]
    assert lowered["tier"] == 5 and "held" not in lowered and "low_uniqueness" in {f["code"] for f in lowered["flags"]}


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
    """Six pairs on one stretch of 21 human bases -> short_mates proof_failed -> Tier 5 · Blocked; ordinary width -> Tier 3 · Moderate."""
    members, found = pairs_only([], width=21, discordant=6)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 5 and one["counted_pairs"] == 0
    assert "short_mates" in {each["code"] for each in one["flags"]}
    assert "6 read pairs with one mate on each genome, but none can be shown to count" in one["why"][0]
    assert one["by_sample"][0]["tier"] == 5
    wide, found = pairs_only([], width=300, discordant=6)  # the same pairs in a place of ordinary width, whose reads were not kept: counted as the engine counted them
    two = rank_transfers([found], wide, CALLING, 1, "kshv")[0]
    assert two["tier"] == 3 and "held" not in two and "counted_pairs" not in two


def test_pairs_whose_stored_reads_show_no_human_mate_of_thirty_bases_do_not_count():
    short = [pair_row(number, (1100, 1120)) for number in range(8)]  # 21 bases of the human genome, 100 of the donor
    members, found = pairs_only(short)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 5 and one["counted_pairs"] == 0
    assert "8 read pairs with one mate on each genome, but none can be shown to count: a pair counts when its stored reads show a human mate of 30 or more bases" in one["why"][0]
    long = [pair_row(number, (1100, 1139)) for number in range(8)]
    members, found = pairs_only(long)
    two = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert two["tier"] == 3 and "held" not in two and "counted_pairs" not in two
    members, found = pairs_only([pair_row(number, (1100, 1139)) for number in range(4)] + short[:4])  # four of eight count (<5 -> short_mates -> Tier 5 Blocked)
    three = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert three["tier"] == 5 and three["counted_pairs"] == 4 and "only 4 can be shown to count" in three["why"][0]
    members, found = pairs_only([pair_row(number, (1100, 1139)) for number in range(2)], discordant=8)  # the engine counted 8; only 2 stored count -> Tier 5 Blocked
    four = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert four["tier"] == 5 and four["counted_pairs"] == 2 and "only 2 can be shown to count (the reads of 2 are stored)" in four["why"][0]


def test_copies_of_one_molecule_count_once():
    copies = [pair_row(number, (1100, 1139), start=0) for number in range(8)]  # eight rows that begin at the same bases on both genomes
    copies = [[kind, f"copy{number}", near, [[far[0][0] - number * 11, far[0][1] - number * 11, 0, 0, "-"]], flags] for number, (kind, _, near, far, flags) in enumerate(copies)]
    members, found = pairs_only(copies)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["counted_pairs"] == 1 and one["tier"] == 5
    members, found = pairs_only([pair_row(number, (1100, 1139), start=None) for number in range(6)])  # six molecules -> Tier 3 Moderate
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 3
    # a molecule begins at the first base of a match on the forward strand and at the last base on the other: copies that were read to other lengths are still one molecule
    ragged = [[0, f"copy{number}", [[1100, 1139 + number, 0, 0, "+"]], [[1 + number, 100, 0, 0, "-"]], 2] for number in range(8)]
    members, found = pairs_only(ragged)
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["counted_pairs"] == 1
    moved = [[0, f"molecule{number}", [[1100 + number, 1139, 0, 0, "+"]], [[1, 100 + number, 0, 0, "-"]], 2] for number in range(6)]  # begin at other bases, so they are six
    members, found = pairs_only(moved)
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 3


def test_a_row_that_is_not_a_uniquely_placed_pair_with_one_mate_on_each_genome_is_no_pair_that_counts():
    rows = [pair_row(number, (1100, 1139), flags=0) for number in range(8)] + [pair_row(number, (1100, 1139), kind=1) for number in range(8)]  # not unique; two mates on the recipient
    members, found = pairs_only(rows, discordant=8)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["counted_pairs"] == 0 and one["tier"] == 5


def test_both_ends_are_found_only_when_each_join_is_proven():
    left, right = {**point(100, 3, donor=50), "reach": [120, 90]}, {**point(130, 3, donor=70, flank="R", orientation="+"), "reach": [90, 22]}
    members = [locus("a", 1, [left, right], discordant=1, fragments=6)]
    one = rank_transfers([transfer(members, discordant=1)], members, CALLING, 1, "hiv")[0]
    assert not one["both_flanks"] and one["tier"] == 3 and "one_sided" in {each["code"] for each in one["flags"]}  # second end unproven -> P3 Moderate (T3)
    assert one["ev_grade"] == "P3" and one["disposition"] == "pass" and "held" not in one
    members = [locus("a", 1, [left, {**right, "reach": [90, 60]}], discordant=1, fragments=6)]
    two = rank_transfers([transfer(members, discordant=1)], members, CALLING, 1, "hiv")[0]
    assert two["both_flanks"] and two["tier"] == 2  # both ends proven (min 2 split each) + >=1 pair -> Tier 2 Strong


def test_a_shared_stretch_at_the_join_is_said_in_the_cautions():
    joined = {**point(100, 8, donor=50), "reach": [90, 40], "microhomology": 24.0}
    members = [locus("a", 1, [joined], discordant=2)]
    found = rank_transfers([transfer(members, discordant=2)], members, CALLING, 1, "d")[0]
    assert found["tier"] == 5 and found["ev_grade"] == "P4" and found["disposition"] == "artifact" and "held" not in found
    text = next(each["text"] for each in found["flags"] if each["code"] == "short_overhang")
    assert "share 24 bases" in text and "16 bases" in text and "30 or more" in text
    assert "share 24 bases there" in found["why"][0] and "runs 16 bases into the d" in found["why"][0]


def three_samples(strong, fragments=(9, 7, 8), **more):
    """One place seen in three samples with `fragments` of the donor "d" in each, and the reads of the donor that each sample has."""
    members = [locus(name, number, [point(100, 6, donor=50)], viruses={"d": count}, fragments=count, discordant=2, **more)
               for number, (name, count) in enumerate(zip("abc", fragments), 1)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": strong}
    return rank_transfers([transfer(members, virus="d", discordant=6)], members, CALLING, 3, "d", noise)[0]


def test_a_place_that_shows_in_a_sample_without_the_donor_is_blocked_and_says_which():
    found = three_samples({"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}})  # b has 0 reads of the donor and 7 fragments (p<0.05 smooth binomial)
    assert found["tier"] == 5 and found["held"] == 2 and found["disposition"] == "ambiguous"
    assert {row["sample"]: row["tier"] for row in found["by_sample"]} == {"a": 2, "b": 5, "c": 2}  # each sample is judged by its own reads of the donor
    assert "donor_absent" in {each["code"] for each in found["flags"]}
    assert any(text.startswith("b has no read that matches the d well, yet 7 fragments here match it") for text in found["why"])
    assert not any(text.startswith("unrelated fragments") for text in found["why"])  # blocked call omits chance sentence
    for allowed in ({"a": {"d": 5000}, "b": {"d": 3}, "c": {"d": 400}},  # 7 fragments vs 3 reads: smooth binomial p>=0.05 -> allowed
                    {"a": {"d": 5000}, "b": {"d": 4}, "c": {"d": 400}},
                    {"a": {"d": 5000}, "b": {"d": 30}, "c": {"d": 400}}):
        again = three_samples(allowed)
        assert again["tier"] == 2 and "held" not in again and "donor_absent" not in {each["code"] for each in again["flags"]}


def test_what_is_not_known_of_the_donor_in_a_sample_is_not_held_against_a_place():
    assert three_samples(None)["tier"] == 2  # no reads of the donor were counted
    assert three_samples({"a": {"d": 5000}, "c": {"d": 400}})["tier"] == 2  # none for sample b
    assert three_samples({"a": {"d": 5000}, "b": {"x": 3}, "c": {"d": 400}})["tier"] == 2  # none for this donor sequence in b
    assert three_samples({"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}}, fragments=(9, 2, 8))["tier"] == 2  # two stray fragments are what chance gives
    members = [locus("a", 1, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2)]
    noise = {"alone": {"a": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 0}}}
    assert rank_transfers([transfer(members, discordant=2)], members, CALLING, 1, "d", noise)[0]["tier"] == 2  # a transfer that names no donor sequence has nothing to check


def test_the_order_puts_a_blocked_call_after_a_clean_lower_tier_call():
    members = [locus(name, number, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2) for number, name in enumerate("abc", 1)]
    members += [locus("a", 9, [point(900, 3, donor=5)], chr="chr2", start=5000, stop=5300, viruses={"d": 3}, discordant=0, fragments=3, split=3)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}}}
    transfers = [transfer(members[:3], virus="d", discordant=6), transfer(members[3:], chr="chr2", start=5000, stop=5300, discordant=0, virus="d")]
    ranked = rank_transfers(transfers, members, CALLING, 3, "d", noise)
    assert [(each["chr"], each["tier"], bool(each.get("held"))) for each in ranked] == [("chr2", 3, False), ("chr1", 5, True)]


# The thresholds of the rule, each held at its edge: one base more or less must change the answer.

def test_a_join_is_read_through_from_35_bases_on_each_side_and_30_of_the_shorter_side_that_only_one_genome_explains():
    def tier(reach, shared=None):
        return tier_of({**point(100, 6, donor=50), "reach": reach, "microhomology": shared}, 2, False, CALLING)

    assert (tier([35, 90]), tier([34, 90])) == (2, 5)  # the recipient side: 35 bases pass, 34 fail proof floor -> Tier 5
    assert (tier([90, 35]), tier([90, 34])) == (2, 5)  # the donor side
    assert (tier([35, 35], shared=5), tier([35, 35], shared=6)) == (2, 5)  # 5 shared bases leave 30 clear, 6 leave 29
    assert (tier([60, 90], shared=30), tier([60, 90], shared=31)) == (2, 5)  # of the shorter side, 30 or 29 bases are left


def test_v4_proof_flags_and_per_sample_parity():
    """Replaces legacy `short_overhang` test with V4 `_proof_flags` and checks `per_sample` parity."""
    base = {**point(100, 6, donor=50), "reach": [27, 90]}
    assert _proof_flags(base, 2, None, CALLING)["short_overhang_sub28"] is True
    assert _proof_flags(base, 5, None, CALLING)["short_overhang_sub28"] is False
    near = {**point(100, 6, donor=50), "reach": [34, 90]}
    assert _proof_flags(near, 2, None, CALLING)["near_overhang_28_34"] is True
    assert _proof_flags({**base, "reach": [35, 90]}, 0, None, CALLING)["short_overhang_sub28"] is False
    assert _proof_flags({**base, "reach": None}, 0, None, CALLING)["short_overhang_sub28"] is False
    # Single-sample transfer: per_sample tier must match rank_transfers tier across V4 gates
    bp = {**point(100, 6, donor=50), "reach": [27, 90]}
    members = [locus("a", 1, [bp], discordant=2)]
    tr = rank_transfers([transfer(members, discordant=2)], members, CALLING, 1, "d")[0]
    assert tr["tier"] == 5 and tr["by_sample"][0]["tier"] == tr["tier"]
    # LR VAF uses ref_span + alt_span over stale/clamped local_depth
    lr_m = {"n_span": 1, "platform": "hifi", "min_flank": 600, "min_mapq": 40, "ref_span": 12, "alt_span": 1, "local_depth": 5}
    lr_loc = locus("lr1", 9, [point(200, 1, donor=50)], fragments=1, split=1, discordant=0, source="longread", meth=lr_m, long_reads=[["r1"]])
    tr_lr = rank_transfers([transfer([lr_loc], discordant=0, split=1, source="longread", meth=lr_m)], [lr_loc], CALLING, 1, "d")[0]
    assert tr_lr["ev_grade"] == "P2" and tr_lr["tier"] == 2


def test_tier_edges_fragments_split_pairs_and_canonical_scar():
    # Tier 1 needs both_flanks_2 + >=3 frags + >=1 pair + canonical_scar
    assert tier_of(point(100, 3, donor=50), 1, True, CALLING, canonical_scar=True) == 1
    # V4 ev_grade_of counts proven 2-split + 1-pair low-VAF somatic calls as P3 (Tier 3)
    assert tier_of(point(100, 2, donor=50), 1, True, CALLING, canonical_scar=True) == 3
    assert tier_of(point(100, 2, donor=50), 0, True, CALLING, canonical_scar=True) == 4
    assert tier_of(point(100, 3, donor=50), 0, True, CALLING, canonical_scar=True) == 3
    # Tier 2 needs both_flanks_2 + >=3 frags + >=1 pair, OR >=5 frags (>=2 split) + >=2 pairs
    assert (tier_of(point(100, 5, donor=50), 2, False, CALLING), tier_of(point(100, 4, donor=50), 2, False, CALLING)) == (2, 3)
    assert (tier_of(point(100, 5, donor=50), 2, False, CALLING), tier_of(point(100, 5, donor=50), 1, False, CALLING)) == (2, 3)
    assert tier_of({**point(100, 5, donor=50), "split": 1}, 2, False, CALLING) == 4  # <2 split cannot reach T2 or T3
    assert tier_of(point(100, 3, donor=50), 1, True, CALLING, canonical_scar=False) == 2


def test_pairs_counting_edges_and_engine_bound():
    sure = point(100, 6, donor=50)
    assert tier_of(sure, 4, False, CALLING, pairs=2) == 2  # >=2 pairs count -> Tier 2 Strong
    assert tier_of(sure, 4, False, CALLING, pairs=1) == 3  # only 1 counts (<2 needed for 1-sided Tier 2) -> Tier 3
    assert tier_of(sure, 0, False, CALLING) == 3  # no pair at all -> Tier 3 Moderate
    assert tier_of(point(100, 3, donor=50), 0, False, CALLING) == 3 and tier_of(point(100, 2, donor=50), 0, False, CALLING) == 4
    assert tier_of(None, 5, False, CALLING, pairs=5) == 3 and tier_of(None, 5, False, CALLING, pairs=4) == 5  # short_mates -> Tier 5 Blocked
    assert tier_of(None, 4, False, CALLING, pairs=9) == 4  # more pairs than engine counted are not believed


def test_a_place_of_29_bases_holds_no_mate_of_30_bases_and_one_of_30_bases_may():
    for width, tier in ((29, 5), (30, 3)):
        members, found = pairs_only([], width=width, discordant=6)  # reads that were not kept: a place that is wide enough counts its pairs as the engine did
        assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == tier
        members, found = pairs_only([pair_row(number, (1000, 1000 + width - 1)) for number in range(6)], width=width)  # mates as wide as the place
        one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
        assert one["tier"] == tier and ("counted_pairs" in one) == (tier == 5)


def test_a_pair_counts_from_a_human_mate_of_30_bases_and_from_a_donor_mate_of_30_bases():
    def ranked(human, donor=(1, 100)):
        members, found = pairs_only([pair_row(number, human, donor=donor) for number in range(8)])
        return rank_transfers([found], members, CALLING, 1, "kshv")[0]

    assert ranked((1100, 1129))["tier"] == 3 and ranked((1100, 1128))["tier"] == 5  # 30 bases of the human genome, or 29
    assert ranked((1100, 1139), (1, 30))["tier"] == 3 and ranked((1100, 1139), (1, 29))["tier"] == 5  # and of the donor
    failing = ranked((1100, 1139), (1, 29))
    assert failing["counted_pairs"] == 0 and "short_mates" in {f["code"] for f in failing["flags"]}


def test_a_human_mate_may_lie_up_to_50_bases_outside_the_place_and_no_further():
    def tier(human):  # the place is 1000 to 1299
        members, found = pairs_only([pair_row(number, human) for number in range(8)])
        return rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"]

    assert (tier((1349, 1378)), tier((1350, 1379))) == (3, 5)  # the first base is 50 bases past the end of the place, or 51
    assert (tier((921, 950)), tier((920, 949))) == (3, 5)  # the last base is 50 bases before its start, or 51


def test_a_human_mate_of_30_bases_far_from_the_place_does_not_make_a_pair_of_21_bases_in_the_place_count():
    """The mechanism of the rule: the match of 21 bases that put the pair in this place is chance, and its real mate lies elsewhere."""
    rows = [[0, f"pair{number}", [[1100, 1120, 0, 0, "+"], [6100, 6159, 0, 0, "+"]], [[1 + number * 11, 100 + number * 11, 0, 0, "-"]], 2] for number in range(8)]
    members, found = pairs_only(rows)
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 5 and one["counted_pairs"] == 0 and "short_mates" in {f["code"] for f in one["flags"]}


def test_the_pairs_that_count_are_never_more_than_the_engine_counted_in_each_place():
    rows = [pair_row(number, (1100, 1139)) for number in range(6)]
    members = [locus("a", 1, [], discordant=2, split=0, fragments=2, detail=rows), locus("b", 2, [], discordant=5, split=0, fragments=5, detail=rows[:1])]
    assert real_pairs(members) == {"pairs": 3, "stored": 3, "total": 7}  # 2 of the 6 rows that the first place holds, and the 1 of the second
    one = rank_transfers([transfer(members, discordant=7, split=0)], members, CALLING, 2, "kshv")[0]
    assert one["counted_pairs"] == 3 and one["tier"] == 5 and "short_mates" in {f["code"] for f in one["flags"]}


def test_a_stored_row_that_also_carries_a_junction_counts_like_any_other_pair_row():
    """The engine left such a pair out of `discordant` where its junction lies in the place, which a stored row cannot show; leaving the rows out would leave a deep place, whose rows
    are mostly junction rows, with no pair to show at all. The count stays under the engine's own."""
    junction = JUNCTION | UNIQUE
    members, found = pairs_only([pair_row(number, (1100, 1139), flags=junction) for number in range(8)])
    one = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert one["tier"] == 3 and "counted_pairs" not in one and "held" not in one
    short = [pair_row(number, (1100, 1120)) for number in range(6)]  # six pairs whose human matches are 21 bases, and eight junction rows that are long
    members, found = pairs_only(short + [pair_row(number + 6, (1100, 1139), flags=junction) for number in range(8)], discordant=6)
    assert real_pairs(members)["pairs"] == 6  # the known limit of counting the junction rows: they stand in for pairs, and the engine's own count bounds them


def test_a_sample_is_judged_from_3_fragments_and_fails_above_twice_its_reads_of_the_donor():
    # V4 unified smooth conditional binomial with 2x floor: strong=0 -> fr>=6; strong=1 -> fr>=8; strong=2 -> fr>=11; strong=3 -> fr>=13
    for strong, fragments, tier in (({"d": 0}, (9, 6, 8), 5), ({"d": 0}, (9, 5, 8), 2),
                                    ({"d": 1}, (9, 7, 8), 2), ({"d": 1}, (9, 8, 8), 5),
                                    ({"d": 3}, (9, 12, 8), 2), ({"d": 3}, (9, 13, 8), 5)):
        assert three_samples({"a": {"d": 5000}, "b": strong, "c": {"d": 400}}, fragments=fragments)["tier"] == tier, (strong, fragments)


def test_a_call_that_had_both_ends_pre_gate_and_failed_proof_keeps_held():
    left, right = {**point(100, 3, donor=50), "reach": [120, 20]}, {**point(130, 3, donor=70, flank="R", orientation="+"), "reach": [90, 22]}
    members = [locus("a", 1, [left, right], discordant=3, fragments=6)]
    one = rank_transfers([transfer(members, discordant=3)], members, CALLING, 1, "hiv")[0]
    assert one["tier"] == 5 and one["ev_grade"] == "P4" and one["disposition"] == "artifact" and "held" not in one
    members = [locus("a", 1, [left, right], discordant=0, fragments=6)]  # with 0 pairs, pre-gate was Tier 3 (not <=2), so not held
    assert "held" not in rank_transfers([transfer(members, discordant=0)], members, CALLING, 1, "hiv")[0]
    assert one["why"][0].endswith("no read runs more than 20 bases into the hiv (35 are needed for the join to count as read through)")


def test_the_sample_that_is_named_has_the_widest_gap_and_the_others_are_counted():
    found = three_samples({"a": {"d": 5000}, "b": {"d": 1}, "c": {"d": 0}})  # b has 7 fragments and 1 read (passes), c has 8 fragments and 0 reads (fails smooth binomial)
    said = next(text for text in found["why"] if "well, yet" in text)
    assert said.startswith("c has no read that matches the d well, yet 8 fragments here match it: ")
    flag = next(each["text"] for each in found["flags"] if each["code"] == "donor_absent")
    assert flag.startswith("1 sample has more than twice as many fragments of the donor here as reads that match it well (for example c: 8 fragments, 0 reads).")
    found2 = three_samples({"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 0}})
    assert "(1 other sample too): " in next(text for text in found2["why"] if "well, yet" in text)
    flag2 = next(each["text"] for each in three_samples({"a": {"d": 5000}, "b": {"d": 1}, "c": {"d": 400}}, fragments=(9, 8, 8))["flags"] if each["code"] == "donor_absent")
    assert "(for example b: 8 fragments, 1 read)" in flag2  # not "1 reads"


def test_donor_absent_blocks_low_support_calls_into_tier_5():
    cut = [locus(name, number, [point(100, 4)], viruses={"d": 9}, fragments=9, discordant=0, split=0) for number, name in enumerate("ab", 1)]
    noise = {"alone": {"a": 10, "b": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}}}
    found = rank_transfers([transfer(cut, virus="d", discordant=0, split=0)], cut, CALLING, 2, "d", noise)[0]
    assert found["tier"] == 5 and "held" not in found and "donor_absent" in {f["code"] for f in found["flags"]}
    assert {row["sample"]: row["tier"] for row in found["by_sample"]} == {"a": 4, "b": 5}


def test_donor_absent_blocks_two_fragment_join_into_tier_5_with_flag():
    members = [locus(name, number, [point(100, 2, donor=50)], viruses={"d": 9}, fragments=9, discordant=0, split=2) for number, name in enumerate("ab", 1)]
    noise = {"alone": {"a": 10, "b": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}}}
    found = rank_transfers([transfer(members, virus="d", discordant=0)], members, CALLING, 2, "d", noise)[0]
    assert found["tier"] == 5 and "held" not in found
    assert "donor_absent" in {each["code"] for each in found["flags"]} and any("well, yet" in text for text in found["why"])
    assert {row["sample"]: row["tier"] for row in found["by_sample"]} == {"a": 4, "b": 5}


def test_the_check_of_the_donor_judges_the_donor_of_the_call_only():
    """Documented in docs/results-format.md: the call's donor is the sequence that most fragments of the place match; a sample whose own fragments there are of another sequence
    that it lacks is not judged by it."""
    members = [locus("a", 1, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2),
               locus("b", 2, [point(100, 6, donor=50)], viruses={"x": 7}, fragments=7, discordant=2)]
    noise = {"alone": {"a": 10, "b": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000, "x": 0}, "b": {"d": 400, "x": 0}}}
    found = rank_transfers([transfer(members, virus="d", discordant=4)], members, CALLING, 2, "d", noise)[0]
    assert found["tier"] == 2 and "held" not in found


def test_the_sentence_about_the_join_names_the_donor_of_the_join_and_the_one_about_the_samples_names_the_donor_that_was_checked():
    labels = {"x": "HBV", "y": "HPV16"}
    join = {**point(100, 6, donor=50), "donor_chrom": "y"}  # the join is to one sequence, and most fragments of the place match another
    members = [locus(name, number, [join], viruses={"x": count}, fragments=count, discordant=2) for number, (name, count) in enumerate(zip("abc", (9, 7, 8)), 1)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"x": 5000}, "b": {"x": 0}, "c": {"x": 400}}}
    found = rank_transfers([transfer(members, virus="x", discordant=6)], members, CALLING, 3, "donor", noise, labels)[0]
    assert found["tier"] == 5 and found["held"] == 2
    assert found["why"][0].startswith("6 fragments with a split read join chr1:100 to HPV16:50")
    assert any(text.startswith("b has no read that matches the HBV well, yet 7 fragments here match it") for text in found["why"])
    short = {**join, "reach": [120, 22]}  # and the side that is too short is named by the join's sequence as well
    members = [locus("a", 1, [short], discordant=1)]
    assert "no read runs more than 22 bases into the HPV16 (35 are needed" in rank_transfers([transfer(members, virus="x", discordant=1)], members, CALLING, 1, "donor", None, labels)[0]["why"][0]
    cut = [locus("a", 1, [{**point(100, 30), "donor_chrom": None}], viruses={"x": 30}, fragments=30, discordant=10, split=0)]  # a cut names no sequence of its own: the one that most fragments match
    found = rank_transfers([transfer(cut, virus="x", discordant=10, split=0)], cut, CALLING, 1, "donor", None, labels)[0]
    assert found["why"][0] == "30 fragments end at chr1:100, but no read runs on into the HBV to say where"


def test_a_call_that_a_check_blocked_has_no_chance_sentence_and_the_others_have_one():
    quiet = {"alone": {"a": 10}, "genome": 3.1e9, "reach": 450}
    members = [locus("a", 1, [], discordant=6, split=0, fragments=6, start=1000, stop=1020)]  # six pairs in a place of 21 bases
    lowered = rank_transfers([transfer(members, discordant=6, split=0)], members, CALLING, 1, "kshv", quiet)[0]
    assert lowered["tier"] == 5 and "short_mates" in {each["code"] for each in lowered["flags"]}
    assert not any(text.startswith("unrelated fragments") for text in lowered["why"]) and "log10_e" in lowered and "chance" in lowered
    members = [locus("a", 1, [], discordant=6, split=0, fragments=6, start=1000, stop=1299)]  # the same pairs in a place that can hold their mates, reads not kept
    ordinary = rank_transfers([transfer(members, discordant=6, split=0)], members, CALLING, 1, "kshv", quiet)[0]
    assert ordinary["tier"] == 3 and "held" not in ordinary and ordinary["why"][-1].startswith("unrelated fragments would pile up like this")


def test_ranking_the_same_transfers_again_leaves_no_marker_of_the_first_ranking():
    members = [locus(name, number, [point(100, 6, donor=50)], viruses={"d": 9}, fragments=9, discordant=2) for number, name in enumerate("abc", 1)]
    found = [transfer(members, virus="d", discordant=6)]
    noise = {"alone": {"a": 10, "b": 10, "c": 10}, "genome": 3.1e9, "reach": 450, "strong": {"a": {"d": 5000}, "b": {"d": 0}, "c": {"d": 400}}}
    first = rank_transfers(found, members, CALLING, 3, "d", noise)[0]
    assert first["tier"] == 5 and first["held"] == 2
    noise["strong"]["b"]["d"] = 30  # the sample that lacked the donor has reads of it now
    again = rank_transfers(found, members, CALLING, 3, "d", noise)[0]
    assert again is first and again["tier"] == 2 and "held" not in again
    members, found = pairs_only([pair_row(number, (1100, 1120)) for number in range(8)])
    first = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert first["counted_pairs"] == 0 and first["tier"] == 5
    members[0]["detail"] = [pair_row(number, (1100, 1139)) for number in range(8)]  # the reads of the place are better this time
    again = rank_transfers([found], members, CALLING, 1, "kshv")[0]
    assert again["tier"] == 3 and "counted_pairs" not in again and "held" not in again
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
        assert one["tier"] == 3 and "held" not in one and "counted_pairs" not in one, what  # the place counts as the engine counted it
        assert one["by_sample"][0]["tier"] == 3, what
    members, found = pairs_only(short, discordant=9)
    members[0]["detail"] = 5  # reads that are not a list of rows
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 3
    members, found = pairs_only([*short, good], discordant=9)  # the same place with every row as it should be: it is the malformed row that makes the difference
    assert rank_transfers([found], members, CALLING, 1, "kshv")[0]["tier"] == 5


def test_a_breakpoint_whose_reach_or_microhomology_is_not_made_of_numbers_is_not_judged_by_it():
    for reach, shared in (([123, None], None), (["a", 90], None), ([90, 90], "x"), ("ab", None), (5, None), ([None, None], 3), ([20], None), ([], None), ([20, 90, 90], None)):  # and a reach of fewer or more than two numbers
        joined = {**point(100, 6, donor=50), "reach": reach, "microhomology": shared}
        assert tier_of(joined, 2, False, CALLING) == 2 and tier_of(joined, 2, False, CALLING, floor=False) == 2, (reach, shared)  # as before reach was kept
        assert not _proof_flags(joined, 0, None, CALLING)["short_overhang_sub28"], (reach, shared)
        members = [locus("a", 1, [joined], discordant=2)]
        found = rank_transfers([transfer(members, discordant=2)], members, CALLING, 1, "d")[0]  # it must not raise
        assert found["tier"] == 2 and "short_overhang" not in {each["code"] for each in found["flags"]}, (reach, shared)


def test_the_rows_that_loci_stores_are_the_rows_that_the_ranking_reads_back():
    """`loci.detail` writes what `rank.real_pairs` reads. If one changed its layout without the other, rows would not be read and pairs would count as the engine counted them."""
    assert (JUNCTION, UNIQUE) == (1, 2)  # what docs/results-format.md says of the flags

    def match(chrom, first, last, strand="+"):
        return SimpleNamespace(chrom=chrom, start=first, end=last, before=0, after=0, strand=strand)

    def pairs(human, junctions=()):
        return [SimpleNamespace(name=f"p{each}", kind="1Md_1Mr", junctions=list(junctions), unique=True, recipient=((match("chr1", 1100, 1099 + human),), ()),
                                donor=((), (match("d", 1 + each * 11, 100 + each * 11, "-"),))) for each in range(8)]

    for human, tier in ((40, 3), (21, 5)):  # 40 bases of the human genome count -> Tier 3, 21 fail short_mates -> Tier 5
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
    assert by_chr["chr2"]["is_vector"] is True and by_chr["chr2"]["tier"] == 5 and by_chr["chr2"]["held"] == 2
    assert by_chr["chr2"]["by_sample"][0]["tier"] == 5
    assert by_chr["chr2"]["te_fingerprint"]["verdict"] == "lab_vector"
    assert "lab_vector" in {f["code"] for f in by_chr["chr2"]["flags"]}
    assert "known_human_te_site" not in {f["code"] for f in by_chr["chr2"]["flags"]}

    assert by_chr["chr3"]["virus"] == "pUC19" and by_chr["chr3"]["is_vector"] is True
    assert by_chr["chr3"]["tier"] == 5

    assert by_chr["chr4"]["virus"] == "pUC19" and by_chr["chr4"]["is_vector"] is True
    assert by_chr["chr4"]["tier"] == 5 and by_chr["chr4"]["held"] == 2

    assert by_chr["chr5"]["virus"] == "hpv18" and not by_chr["chr5"].get("is_vector")
    assert by_chr["chr5"]["tier"] == 2 and "held" not in by_chr["chr5"]

    assert by_chr["chr6"]["virus"] == "Tn3" and by_chr["chr6"]["virus"] in by_chr["chr6"]["viruses"]
    assert by_chr["chr6"]["is_vector"] is True and by_chr["chr6"]["tier"] == 5 and by_chr["chr6"]["held"] == 2
    assert any(f["code"] == "lab_vector" and "Internal break" in f["text"] for f in by_chr["chr6"]["flags"])

    assert by_chr["chr7"]["virus"] == "hpv18" and not by_chr["chr7"].get("is_vector")

    # Idempotent when ranked again
    again = rank_transfers(ranked, m1 + m2 + m3 + m4 + m5 + m6, CALLING, 1, "panel", contigs=contigs, repeats=repeats)
    assert [(r["chr"], r["virus"], r["tier"], r.get("held")) for r in again] == [(r["chr"], r["virus"], r["tier"], r.get("held")) for r in ranked]


def test_artifact_gate_blocks_controls_mitochondrial_unplaced_low_uniqueness_and_shared_te():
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

    # Negative control: blocked to Tier 5, raw_tier == 2 (label-blind biological tier!), held == 2
    ctrl = one("chr1", virus="P_dmel")
    assert ctrl["tier"] == 5 and ctrl["raw_tier"] == 2 and ctrl["held"] == 2 and ctrl["by_sample"][0]["tier"] == 5
    assert "negative_control" in {f["code"] for f in ctrl["flags"]}
    # Mitochondrial
    for chrom in ("chrM", "MT", "chrm"):
        mito = one(chrom)
        assert mito["tier"] == 5 and mito["held"] == 2 and mito["by_sample"][0]["tier"] == 5, chrom
        assert "mitochondrial" in {f["code"] for f in mito["flags"]}, chrom
    # Unplaced / random / alt / fix / decoy / EBV / HLA / GL / KI
    for chrom in ("chrUn_GL000214v1", "chrUn_KI270752v1", "chr14_GL000225v1_random", "chr6_GL000251v2_alt", "chr1_KN196472v1_fix", "chrEBV", "hs37d5", "HLA-A*01:01", "GL000220.1", "KI270752.1", "chr1_decoy"):
        unp = one(chrom)
        assert unp["tier"] == 5 and unp["held"] == 2 and unp["by_sample"][0]["tier"] == 5, chrom
        assert "unplaced_contig" in {f["code"] for f in unp["flags"]}, chrom
    # Resolved low_uniqueness repeat pile-up -> Tier 5 Blocked + held
    low_u = one("chr4", unique=2, fragments=20)
    assert low_u["resolved"] is True and low_u["tier"] == 5 and low_u["held"] == 2 and low_u["by_sample"][0]["tier"] == 5
    assert "low_uniqueness" in {f["code"] for f in low_u["flags"]}
    # shared_te inside known human RepeatMasker TE vs outside
    ste_in = one("chr7", virus="IS630")
    assert ste_in["tier"] == 5 and ste_in["held"] == 2 and ste_in["by_sample"][0]["tier"] == 5
    assert "known_human_te_site" in {f["code"] for f in ste_in["flags"]}
    ste_out = one("chr8", virus="IS630")
    assert ste_out["tier"] == 2 and "held" not in ste_out and ste_out.get("outside_known_human_te") is True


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
    assert ranked["tier"] == 3 and "counted_pairs" not in ranked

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
    assert r_sand["tier"] == 5 and "held" not in r_sand and r_sand["by_sample"][0]["tier"] == 5  # discordant=0 -> pre-gate Tier 3 -> not held
    assert "masked_patch" in {f["code"] for f in r_sand["flags"]}

    # Genuine two-sided TSD integration with >=1 spanning pair -> Tier 2 Strong (no contig profile)
    m_real = [locus("s1", 2, [j_l, j_r], chr="chr12", start=47446000, stop=47446800, fragments=8, unique=8, split=8, discordant=1)]
    t_real = transfer(m_real, chr="chr12", start=47446000, stop=47446800, virus="IAP_MIA14", discordant=1)
    r_real = rank_transfers([t_real], m_real, CALLING, 1, "panel")[0]
    assert r_real["both_flanks"] is True and not r_real.get("masked_patch") and r_real["tier"] == 2

    # Mismatched donor_chrom on L vs R does not count as both_flanks
    j_diff_l = {**point(1100, 3, donor=50, flank="L"), "donor_chrom": "v1", "reach": [90, 90]}
    j_diff_r = {**point(1105, 3, donor=50, flank="R"), "donor_chrom": "v2", "reach": [90, 90]}
    m_diff = [locus("s1", 3, [j_diff_l, j_diff_r], start=900, stop=1400, discordant=0)]
    r_diff = rank_transfers([transfer(m_diff, start=900, stop=1400, discordant=0)], m_diff, CALLING, 1, "panel")[0]
    assert not r_diff["both_flanks"] and r_diff["tier"] == 3

    # pool_breakpoints keeps distinct donor_chrom separate even at identical recipient coords
    p1 = {**point(1000, 4, donor=10, flank="L", orientation="+"), "donor_chrom": "Ty3"}
    p2 = {**point(1001, 3, donor=20, flank="L", orientation="+"), "donor_chrom": "KSHV"}
    pooled = pool_breakpoints([{"breakpoints": [p1]}, {"breakpoints": [p2]}], tolerance=3)
    assert len(pooled) == 2 and {p["donor_chrom"] for p in pooled} == {"Ty3", "KSHV"}


def test_clipped_mates_demotes_unresolved_double_clipped_island_and_keeps_genuine_pairs():
    from wallaby.loci import summarize

    def row(idx, near_parts, far_parts=None, flags=UNIQUE):
        return [0, f"r{idx}", near_parts, far_parts or [[10, 109, 0, 0, "+"]], flags]

    # Case 1 (#3246 ISNme4 pattern): 6 distinct double-clipped molecules -> Tier 5 Artifact (clipped_mates_any)
    double_rows = [row(i, [[1000 + i * 20, 1029 + i * 20, 30, 91, "+"]]) for i in range(6)]
    m_clip = [locus("s1", 1, [], chr="chr5", start=2976225, stop=2976256, fragments=29, unique=29, split=0, discordant=29, detail=double_rows)]
    m_clip[0]["counted_pairs_exact"] = 29
    t_clip = transfer(m_clip, chr="chr5", start=2976225, stop=2976256, virus="ISNme4", discordant=29, split=0)
    r_clip = rank_transfers([t_clip], m_clip, CALLING, 1, "panel")[0]
    assert r_clip["tier"] == 5 and r_clip["clipped_mates"] is True
    assert r_clip["by_sample"][0]["tier"] == 5
    assert "clipped_mates" in {f["code"] for f in r_clip["flags"]}
    # Idempotent on re-rank
    r_clip2 = rank_transfers([r_clip], m_clip, CALLING, 1, "panel")[0]
    assert r_clip2["tier"] == 5 and r_clip2["clipped_mates"] is True

    # Case 2: unresolved genuine pairs (unclipped or single-end clipped) stay Tier 3 Moderate
    ok_rows = [row(i, [[1000 + i * 20, 1049 + i * 20, 0, 0 if i % 2 == 0 else 100, "+"]]) for i in range(6)]
    m_ok = [locus("s1", 2, [], chr="chr19", start=1000, stop=1300, fragments=6, unique=6, split=0, discordant=6, detail=ok_rows)]
    t_ok = transfer(m_ok, chr="chr19", start=1000, stop=1300, virus="HIV-1", discordant=6, split=0)
    r_ok = rank_transfers([t_ok], m_ok, CALLING, 1, "panel")[0]
    assert r_ok["tier"] == 3 and "clipped_mates" not in r_ok and "held" not in r_ok

    # Case 3: V4 molecule-deduped clipped_mates_any blocks even resolved calls (unless lr_rep or canonical_scar)
    bp = point(1100, 6, donor=50)
    distinct_double = [row(i, [[1000 + i * 5, 1029 + i * 5, 30, 91, "+"]]) for i in range(6)]
    m_res = [locus("s1", 3, [bp], chr="chr1", start=900, stop=1400, fragments=8, unique=8, split=6, discordant=2, detail=distinct_double)]
    t_res = transfer(m_res, chr="chr1", start=900, stop=1400, virus="HIV-1", discordant=2, split=6)
    r_res = rank_transfers([t_res], m_res, CALLING, 1, "panel")[0]
    assert r_res["tier"] == 5 and r_res["disposition"] == "artifact" and "clipped_mates_any" in r_res["disp_reasons"]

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
    # 1. No publication_proven grade above Confirmed (even with long-read span >= 2 + cis or trans Hi-C)
    bp = {**point(1000, 6, donor=50), "reach": [70, 70], "microhomology": 2}
    m1 = [locus("s1", 1, [bp], chr="chr1", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=1)]
    t_trans = transfer(m1, chr="chr1", virus="HIV-1", split=6, discordant=1, meth={"n_span": 3, "n_simplex_q20": 2, "n_duplex": 1, "host_pct": 70.0, "ins_pct": 65.0, "n_cpg": 20, "ok": True, "cgi_masked": False}, hic={"cis_confirmed": False, "trans_contacts": 10})
    r_trans = rank_transfers([t_trans], m1, CALLING, 1, "panel")[0]
    assert r_trans["tier"] == 1 and "grade" not in r_trans

    t_cis = transfer(m1, chr="chr1", virus="HIV-1", split=6, discordant=1, meth={"n_span": 2, "n_simplex_q20": 2, "n_duplex": 0, "host_pct": None, "ins_pct": None, "n_cpg": 0, "ok": None, "cgi_masked": True}, hic={"cis_confirmed": True, "cis_contacts": 9, "trans_contacts": 1, "ratio": 9.0})
    r_cis = rank_transfers([t_cis], m1, CALLING, 1, "panel")[0]
    assert r_cis["tier"] == 1 and "grade" not in r_cis

    # 2. Assembled contigs: supported reaches Tier 3 Moderate (until LR confirms -> Tier 1); unsupported -> Tier 5 Blocked
    t_asm_ok = transfer(m1, chr="chr1", virus="IS26", split=6, discordant=0, source="assembled",
                        assembly={"consensus_ok": True, "classification": {"status": "known_match"}})
    m_both = [locus("s1", 2, [bp, {**point(1004, 5, donor=500, flank="R", orientation="+"), "reach": [70, 70]}], chr="chr1", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=0)]
    t_asm_ok["loci"] = ["s1:2"]
    t_asm_ok["joins"] = m_both[0]["breakpoints"]
    r_asm_ok = rank_transfers([t_asm_ok], m_both, CALLING, 1, "panel")[0]
    assert r_asm_ok["tier"] == 3 and "contig_unverified" not in r_asm_ok

    t_asm_bad = transfer(m1, chr="chr1", virus="assembled_unknown", split=6, discordant=0, source="assembled",
                         assembly={"consensus_ok": True, "classification": {"status": "novel_or_unclassified"}})
    r_asm_bad = rank_transfers([t_asm_bad], m1, CALLING, 1, "panel")[0]
    assert r_asm_bad["tier"] == 5 and r_asm_bad["contig_unverified"] is True

    # 3. MMEJ: |mh| = 15 survives as T2 (>=5 frags, >=2 pairs); |mh| = 24 blocks to T5 in rank_transfers
    bp_mmej = {**point(1000, 6, donor=50), "reach": [80, 80], "microhomology": 15}
    m_mmej = [locus("s1", 3, [bp_mmej], chr="chr2", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=2)]
    r_mmej = rank_transfers([transfer(m_mmej, chr="chr2", split=6, discordant=2)], m_mmej, CALLING, 1, "panel")[0]
    assert r_mmej["tier"] == 2 and "long_homology_cap" not in r_mmej

    bp_long = {**point(1000, 6, donor=50), "reach": [90, 90], "microhomology": 24}
    m_long = [locus("s1", 4, [bp_long], chr="chr3", start=900, stop=1200, fragments=7, unique=7, split=6, discordant=2)]
    r_long = rank_transfers([transfer(m_long, chr="chr3", split=6, discordant=2)], m_long, CALLING, 1, "panel")[0]
    assert r_long["tier"] == 5 and r_long["long_homology_cap"] is True

    # 4. Unexpected kitome -> Tier 5 Blocked; expected flora stays Tier 2 Strong with flora_chimera_risk flag
    m2p = [locus("s1", 1, [bp], chr="chr4", start=900, stop=1200, fragments=8, unique=8, split=6, discordant=2)]
    contigs = [{"name": "ISFn1", "label": "ISFn1", "kind": "bacterial_te", "length": 1200, "info": {"Organism": "Fusobacterium nucleatum"}}]
    rep = {"checked": 1000, "k": 21, "species": {"oral_flora": {"reads": 10, "checked": 1000, "fraction": 0.01, "risk": "high"}}}
    r_kit = rank_transfers([transfer(m2p, chr="chr4", virus="ISFn1", split=6, discordant=2)], m2p, CALLING, 1, "panel",
                           contigs=contigs, sample_reports={"s1": rep}, sample_meta={"s1": {"tissue": "whole blood"}})[0]
    assert r_kit["tier"] == 5 and r_kit["kitome_demoted"] == 5
    r_flora = rank_transfers([transfer(m2p, chr="chr4", virus="ISFn1", split=6, discordant=2)], m2p, CALLING, 1, "panel",
                             contigs=contigs, sample_reports={"s1": rep}, sample_meta={"s1": {"tissue": "saliva"}})[0]
    assert r_flora["tier"] == 2 and "flora_chimera_risk" in {f["code"] for f in r_flora["flags"]}

    # 5. chrM sets compartment="mitochondrial" and blocks to Tier 5
    r_mito = rank_transfers([transfer(m1, chr="chrM", virus="HIV-1", split=6, discordant=1)], m1, CALLING, 1, "panel")[0]
    assert r_mito["tier"] == 5 and r_mito["compartment"] == "mitochondrial"


def test_round2_rank_and_loci_regressions():
    from wallaby.loci import dedup_sample_counts, merge_samples, pool_breakpoints
    from wallaby.rank import has_both_flanks

    # [C1] Negative deletion microhomology does not trigger long_homology_cap
    bp_neg = {**point(1000, 6, donor=50), "reach": [90, 90], "microhomology": -24}
    m_neg = [locus("s1", 1, [bp_neg], chr="chr1", start=900, stop=1200, fragments=8, unique=8, split=6, discordant=2)]
    r_neg = rank_transfers([transfer(m_neg, chr="chr1", split=6, discordant=2)], m_neg, CALLING, 1, "panel")[0]
    assert r_neg["tier"] == 2 and "long_homology_cap" not in r_neg

    # [C2] per_sample pools/sorts points before best_join (strong split beats earlier weak cut)
    weak_cut = point(1000, 2, donor=None, split=0)
    strong_sp = {**point(1050, 8, donor=25, split=8), "reach": [70, 70]}
    l1 = locus("s1", 1, [weak_cut], chr="chr1", start=900, stop=1050, fragments=2, split=0, discordant=0, score=2.0)
    l2 = locus("s1", 2, [strong_sp], chr="chr1", start=1000, stop=1200, fragments=8, split=8, discordant=2, score=8.0)
    t_ps = transfer([l1, l2], chr="chr1", split=8, discordant=2, breakpoint=strong_sp, joins=[strong_sp, weak_cut])
    r_ps = rank_transfers([t_ps], [l1, l2], CALLING, 1, "panel")[0]
    assert r_ps["by_sample"][0]["breakpoint"]["donor"] == 25 and r_ps["by_sample"][0]["tier"] == 2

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

    # [L5-4] dedup_sample_counts deduplicates overlapping long_reads IDs across co-located LR loci
    lr1 = locus("lr_s", 1, [strong_sp], chr="chr8", start=100, stop=200, reads=3, fragments=3, split=3, discordant=0, unique=3, source="longread", long_reads=[["rA"], ["rB"], ["rC"]])
    lr2 = locus("lr_s", 2, [strong_sp], chr="chr8", start=100, stop=500, reads=2, fragments=2, split=2, discordant=0, unique=2, source="longread", long_reads=[["rB"], ["rD"]])
    ded = dedup_sample_counts([lr1, lr2])
    assert ded["reads"] == 4 and ded["fragments"] == 4 and ded["split"] == 4 and ded["unique"] == 4

    # [C7] chimera_dup requires reads > 4*frags and frags >= 2 and starts == 1 on the SAME member
    m_ok1 = locus("s1", 1, [strong_sp], chr="chr1", start=900, stop=1200, reads=100, fragments=20, split=8, discordant=2, unique=20, diversity={"distinct_human_starts": 10})
    m_ok2 = locus("s2", 2, [strong_sp], chr="chr1", start=900, stop=1200, reads=2, fragments=1, split=1, discordant=0, unique=1, diversity={"distinct_human_starts": 1})
    r_cd_ok = rank_transfers([transfer([m_ok1, m_ok2], chr="chr1", reads=102, split=9, discordant=2, breakpoint=strong_sp, joins=[strong_sp])], [m_ok1, m_ok2], CALLING, 2, "panel")[0]
    assert r_cd_ok["tier"] == 2 and "chimera_dup" not in r_cd_ok
    m_bad = locus("s1", 3, [strong_sp], chr="chr2", start=900, stop=1200, reads=40, fragments=3, split=3, discordant=0, unique=3, diversity={"distinct_human_starts": 1})
    r_cd_bad = rank_transfers([transfer([m_bad], chr="chr2", reads=40, split=3, discordant=0, breakpoint=strong_sp, joins=[strong_sp])], [m_bad], CALLING, 1, "panel")[0]
    assert r_cd_bad["tier"] == 5 and r_cd_bad.get("chimera_dup") is True and "chimera_dup" in {f["code"] for f in r_cd_bad["flags"]}

    # [C8] kitome_joins counts distinct unexpected-kitome samples (not transfer len(samples))
    contigs = [{"name": "ISFn1", "label": "ISFn1", "kind": "bacterial_te", "length": 1200, "info": {"Organism": "Fusobacterium nucleatum"}}]
    rep_low = {"checked": 1000, "k": 21, "species": {"oral_flora": {"reads": 1, "checked": 1000, "fraction": 0.001, "risk": "moderate"}}}
    rep_clean = {"checked": 1000, "k": 21, "species": {}}
    ka = locus("s1", 1, [strong_sp], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=1)
    kb = locus("s2", 2, [strong_sp], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=1)
    t_k = transfer([ka, kb], chr="chr1", virus="ISFn1", split=12, discordant=2, breakpoint=strong_sp, joins=[strong_sp])
    r_k = rank_transfers([t_k], [ka, kb], CALLING, 2, "panel", contigs=contigs, sample_reports={"s1": rep_low, "s2": rep_clean}, sample_meta={"s1": {"tissue": "whole blood"}, "s2": {"tissue": "whole blood"}})[0]
    assert r_k["kitome_demoted"] == 5 and r_k["tier"] == 5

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
    assert r_asm["fragments"] == 4 and r_asm.get("contig_unverified") is True and r_asm["tier"] == 5
    # low_uniq uses deduped unique (2 - 2 = 0 of 4) and blocks to Tier 5 with low_uniqueness flag
    u1 = locus("s1", 12, [bp_l], chr="chr6", start=900, stop=1050, reads=3, fragments=3, split=3, discordant=0, unique=2, detail=[b1, b2])
    u2 = locus("s1", 13, [bp_r], chr="chr6", start=1380, stop=1500, reads=3, fragments=3, split=3, discordant=0, unique=1, detail=[b1, b2])
    r_lu = rank_transfers([transfer([u1, u2], chr="chr6", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])], [u1, u2], CALLING, 1, "panel")[0]
    assert r_lu["fragments"] == 4 and r_lu["tier"] == 5 and "low_uniqueness" in {f["code"] for f in r_lu["flags"]}


def test_prefix_stripped_vector_sentinel_and_mmseqs_assembled_tier_gate():
    contigs = [{"name": "gnl|uv|NGB00847.1:1-64", "label": "TruSeq", "kind": "vector", "length": 64}]
    bp_l = {**point(1000, 4, donor=10, flank="L", orientation="+"), "reach": [70, 70]}
    bp_r = {**point(1004, 4, donor=90, flank="R", orientation="+"), "reach": [70, 70]}
    m_vec = [locus("s1", 1, [bp_l, bp_r], chr="chr1", start=900, stop=1200, fragments=6, unique=6, split=6, discordant=0)]

    # V3| UniVec adapter strips prefix to match screen_v3 vector kind -> is_vector, lab_vector, Tier 5 Blocked
    t_uv = transfer(m_vec, chr="chr1", virus="V3|gnl|uv|NGB00847.1:1-64", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])
    r_uv = rank_transfers([t_uv], m_vec, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_uv["is_vector"] is True and r_uv["tier"] == 5
    assert "lab_vector" in {f["code"] for f in r_uv["flags"]}

    # SENTINEL_yeast -> control (negative_control, Tier 5); SENTINEL_vector -> vector (lab_vector, Tier 5)
    t_sy = transfer(m_vec, chr="chr2", virus="SENTINEL_yeast|NC_001224.1", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])
    r_sy = rank_transfers([t_sy], m_vec, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_sy["is_control"] is True and r_sy["tier"] == 5 and r_sy["raw_tier"] == 3  # discordant=0 -> raw_tier=3!
    assert "negative_control" in {f["code"] for f in r_sy["flags"]}

    t_sv = transfer(m_vec, chr="chr3", virus="SENTINEL_vector|V1", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r])
    r_sv = rank_transfers([t_sv], m_vec, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_sv["is_vector"] is True and r_sv["tier"] == 5

    # Counts-only weak MMseqs2 assembled call -> Tier 5 Blocked; strong MMseqs2 -> Tier 3 Moderate; long-read span -> Tier 1 Complete
    t_weak_mm = transfer(
        m_vec, chr="chr4", virus="VIRAL|NC_001", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r],
        source="assembled",
        assembly={"consensus_ok": True, "low_complexity": False, "classification": {"status": "known_match", "source": "mmseqs2", "hits": 42, "bits": 63.0, "evalue": 1e-8}},
    )
    r_weak_mm = rank_transfers([t_weak_mm], m_vec, CALLING, 1, "panel")[0]
    assert r_weak_mm["tier"] == 5 and r_weak_mm["contig_unverified"] is True

    t_strong_mm = transfer(
        m_vec, chr="chr5", virus="VIRAL|NC_002", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r],
        source="assembled",
        assembly={"consensus_ok": True, "low_complexity": False, "classification": {"status": "known_match", "source": "mmseqs2", "hits": 62, "bits": 95.0, "evalue": 1e-18}},
    )
    r_strong_mm = rank_transfers([t_strong_mm], m_vec, CALLING, 1, "panel")[0]
    assert r_strong_mm["tier"] == 3 and "contig_unverified" not in r_strong_mm

    t_lr_mm = transfer(
        m_vec, chr="chr6", virus="VIRAL|NC_003", split=6, discordant=0, breakpoint=bp_l, joins=[bp_l, bp_r],
        source="assembled", meth={"n_span": 2, "n_simplex_q20": 2, "n_duplex": 0},
        assembly={"consensus_ok": True, "low_complexity": False, "classification": {"status": "known_match", "source": "mmseqs2", "hits": 42, "bits": 63.0, "evalue": 1e-8}},
    )
    r_lr_mm = rank_transfers([t_lr_mm], m_vec, CALLING, 1, "panel")[0]
    assert r_lr_mm["tier"] == 1 and "contig_unverified" not in r_lr_mm


# ---------- Dedicated MECE 5-Tier System tests (#205 / #208 / #209) ----------

def test_mece_five_tier_canonical_scar_both_flanks_2_and_unprofiled_te_fallback():
    contigs = [
        {"name": "piggyBac", "label": "piggyBac", "kind": "foreign_euk_te", "length": 2472, "genes": [], "info": {}},
        {"name": "DF_UNK", "label": "DF_UNK", "kind": "foreign_euk_te", "length": 3000, "genes": [], "info": {"Class": "Unknown/."}},
        {"name": "DF_L1", "label": "DF_L1", "kind": "foreign_euk_te", "length": 6000, "genes": [], "info": {"Class": "LINE/L1."}},
        {"name": "IS110_el", "label": "IS110_el", "kind": "bacterial_mge", "length": 1550, "genes": [], "info": {"Family": "IS110"}},
        {"name": "HAdV5", "label": "hadv5", "kind": "virus", "length": 35938, "genes": [], "info": {}},
    ]

    # 1. piggyBac canonical TSD + TIR with min(L_split, R_split) >= 2 and eff_pairs >= 1 -> Tier 1 · Complete
    pb_l = {**point(1004, 4, donor=1, split=4, flank="L"), "donor_chrom": "piggyBac", "reach": [80, 80]}
    pb_r = {**point(1001, 2, donor=2472, split=2, flank="R"), "donor_chrom": "piggyBac", "reach": [80, 80]}
    m1 = [locus("s1", 1, [pb_l, pb_r], chr="chr1", start=800, stop=1200, fragments=7, unique=7, split=6, discordant=1)]
    r1 = rank_transfers([transfer(m1, chr="chr1", virus="piggyBac", discordant=1, split=6)], m1, CALLING, 1, "panel", contigs=contigs)[0]
    assert r1["tier"] == 1 and r1["tier_label"] == "Tier 1 · Complete"

    # 2. 1-read weaker flank (R_split == 1) CANNOT reach Tier 1 or Tier 2 both-flanks path -> Tier 3 Moderate!
    pb_r1 = {**pb_r, "split": 1, "fragments": 1}
    m2 = [locus("s1", 2, [pb_l, pb_r1], chr="chr2", start=800, stop=1200, fragments=6, unique=6, split=5, discordant=1)]
    r2 = rank_transfers([transfer(m2, chr="chr2", virus="piggyBac", discordant=1, split=5)], m2, CALLING, 1, "panel", contigs=contigs)[0]
    assert r2["tier"] == 3

    # 3. 0 spanning pairs CANNOT reach Tier 1 or Tier 2 even with both_flanks_2 + canonical_scar -> Tier 3 Moderate!
    m3 = [locus("s1", 3, [pb_l, pb_r], chr="chr3", start=800, stop=1200, fragments=6, unique=6, split=6, discordant=0)]
    r3 = rank_transfers([transfer(m3, chr="chr3", virus="piggyBac", discordant=0, split=6)], m3, CALLING, 1, "panel", contigs=contigs)[0]
    assert r3["tier"] == 3

    # 4. Unprofiled TE (Unknown/.) geometry fallback: 2..20 bp TSD & both ends within 15 bp of outer ends -> Tier 1 Complete
    u_l = {**point(1008, 4, donor=3, split=4, flank="L"), "donor_chrom": "DF_UNK", "reach": [80, 80]}
    u_r = {**point(1001, 3, donor=2995, split=3, flank="R"), "donor_chrom": "DF_UNK", "reach": [80, 80]}
    m4 = [locus("s1", 4, [u_l, u_r], chr="chr4", start=800, stop=1200, fragments=8, unique=8, split=7, discordant=1)]
    r4 = rank_transfers([transfer(m4, chr="chr4", virus="DF_UNK", discordant=1, split=7)], m4, CALLING, 1, "panel", contigs=contigs)[0]
    assert r4["tier"] == 1 and r4["mechanism_class"] == "canonical_te"

    # 5. 5'-truncated polyA LINE (3' end at 6000, 12 bp TSD) -> Tier 1 Complete
    l1_l = {**point(1012, 4, donor=3800, split=4, flank="L"), "donor_chrom": "DF_L1", "reach": [80, 80]}
    l1_r = {**point(1001, 3, donor=6000, split=3, flank="R"), "donor_chrom": "DF_L1", "reach": [80, 80]}
    m5 = [locus("s1", 5, [l1_l, l1_r], chr="chr5", start=800, stop=1200, fragments=8, unique=8, split=7, discordant=1)]
    r5 = rank_transfers([transfer(m5, chr="chr5", virus="DF_L1", discordant=1, split=7)], m5, CALLING, 1, "panel", contigs=contigs)[0]
    assert r5["tier"] == 1

    # 6. Zero-TSD TE (IS110, 0 bp TSD at outer ends 1..1550) -> Tier 1 Complete
    z_l = {**point(1000, 4, donor=1, split=4, flank="L"), "donor_chrom": "IS110_el", "reach": [80, 80]}
    z_r = {**point(1001, 3, donor=1550, split=3, flank="R"), "donor_chrom": "IS110_el", "reach": [80, 80]}
    m6 = [locus("s1", 6, [z_l, z_r], chr="chr6", start=800, stop=1200, fragments=8, unique=8, split=7, discordant=1)]
    r6 = rank_transfers([transfer(m6, chr="chr6", virus="IS110_el", discordant=1, split=7)], m6, CALLING, 1, "panel", contigs=contigs)[0]
    assert r6["tier"] == 1

    # 7. Dual-end DNA virus (HAdV-5 with 19 bp deletion, no TSD/TIR) -> V4 P1b Complete (NHEJ break-capture, T1)
    v_l = {**point(1000, 10, donor=1, split=10, flank="L"), "donor_chrom": "HAdV5", "reach": [90, 90]}
    v_r = {**point(1020, 8, donor=4344, split=8, flank="R"), "donor_chrom": "HAdV5", "reach": [90, 90]}
    m7 = [locus("s1", 7, [v_l, v_r], chr="chr7", start=800, stop=1200, fragments=20, unique=20, split=18, discordant=5)]
    r7 = rank_transfers([transfer(m7, chr="chr7", virus="HAdV5", discordant=5, split=18)], m7, CALLING, 1, "panel", contigs=contigs)[0]
    assert r7["tier"] == 1 and r7["ev_grade"] == "P1" and r7["ev_sub"] == "P1b" and r7["disposition"] == "pass"


def test_mece_numt_paralog_flag_and_negative_control_label_blind_raw_tier():
    contigs = [
        {"name": "NC_000845.1", "label": "Sus_scrofa_mt", "kind": "euk_microbe_diet", "length": 16613, "genes": [], "info": {}},
        {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719, "genes": [], "info": {}},
        {"name": "NC_005213.1", "label": "Nanoarchaeum", "kind": "negative_control", "length": 490885, "genes": [], "info": {"sub_kind": "extremophile_archaea"}},
    ]
    bp_ok = {**point(1000, 6, donor=500, split=6), "reach": [80, 80]}
    bp_short = {**point(1000, 6, donor=500, split=6), "reach": [24, 80]}

    # mtDNA hitting human NUMT pseudogene MTATP6P14 -> numt_paralog -> Tier 5 Blocked + human_paralog
    m_numt = [locus("s1", 1, [bp_ok], chr="chr1", fragments=8, unique=8, split=6, discordant=3)]
    r_numt = rank_transfers([transfer(m_numt, chr="chr1", virus="NC_000845.1", genes="MTATP6P14", discordant=3, split=6)], m_numt, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_numt["numt_paralog"] is True and r_numt["tier"] == 5 and r_numt["held"] == 2 and r_numt["mechanism_class"] == "human_paralog"
    assert "numt_paralog" in {f["code"] for f in r_numt["flags"]}

    # mtDNA hitting real nuclear protein-coding gene MTFP1 -> NOT numt_paralog!
    m_mtfp1 = [locus("s1", 2, [bp_ok], chr="chr22", fragments=8, unique=8, split=6, discordant=3)]
    r_mtfp1 = rank_transfers([transfer(m_mtfp1, chr="chr22", virus="NC_000845.1", genes="MTFP1", discordant=3, split=6)], m_mtfp1, CALLING, 1, "panel", contigs=contigs)[0]
    assert not r_mtfp1.get("numt_paralog") and r_mtfp1["tier"] == 2

    # Non-mtDNA donor (HIV-1) near MTCO1P15 -> NOT numt_paralog!
    m_hiv = [locus("s1", 3, [bp_ok], chr="chr1", fragments=8, unique=8, split=6, discordant=3)]
    r_hiv = rank_transfers([transfer(m_hiv, chr="chr1", virus="K03455.1", genes="MTCO1P15", discordant=3, split=6)], m_hiv, CALLING, 1, "panel", contigs=contigs)[0]
    assert not r_hiv.get("numt_paralog") and r_hiv["tier"] == 2

    # Negative control archaeon passing ALL biological/proof gates -> tier=5, raw_tier=2 (live ageing alarm!)
    m_nc_clean = [locus("s1", 4, [bp_ok], chr="chr3", fragments=8, unique=8, split=6, discordant=3)]
    r_nc_clean = rank_transfers([transfer(m_nc_clean, chr="chr3", virus="NC_005213.1", discordant=3, split=6)], m_nc_clean, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_nc_clean["is_control"] is True and r_nc_clean["tier"] == 5 and r_nc_clean["raw_tier"] == 2 and r_nc_clean["held"] == 2

    # Negative control archaeon failing short_overhang -> tier=5, raw_tier=5 (NO false ageing alarm!)
    m_nc_so = [locus("s1", 5, [bp_short], chr="chr4", fragments=8, unique=8, split=6, discordant=3)]
    r_nc_so = rank_transfers([transfer(m_nc_so, chr="chr4", virus="NC_005213.1", discordant=3, split=6)], m_nc_so, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_nc_so["is_control"] is True and r_nc_so["tier"] == 5 and r_nc_so["raw_tier"] == 5 and r_nc_so["ev_grade"] == "P4" and "held" not in r_nc_so

    # gene_table preserves best_tier == 5 when all transfers in a gene are Tier 5 · Blocked
    gt = gene_table([r_numt])
    assert gt[0]["gene"] == "MTATP6P14" and gt[0]["best_tier"] == 5


def test_mece_single_mol_longread_and_proof_failed_monotonicity():
    contigs = [{"name": "piggyBac", "label": "piggyBac", "kind": "foreign_euk_te", "length": 2472, "genes": [], "info": {}}]
    # Single-molecule HiFi (n_span == 1) with L+R split=1 + canonical TSD+TIR passes 6 gates -> Tier 2 Strong
    l1 = {**point(1004, 1, donor=1, split=1, flank="L"), "donor_chrom": "piggyBac", "reach": [80, 80]}
    r1 = {**point(1001, 1, donor=2472, split=1, flank="R"), "donor_chrom": "piggyBac", "reach": [80, 80]}
    m_lr = [locus("s1", 1, [l1, r1], chr="chr1", start=800, stop=1200, fragments=1, unique=1, split=1, discordant=0)]
    meth_1mol = {"n_span": 1, "platform": "hifi", "min_flank": 1500, "min_mapq": 60, "local_depth": 30}
    tr_lr = transfer(m_lr, chr="chr1", virus="piggyBac", discordant=0, split=1, meth=meth_1mol)
    out = rank_transfers([tr_lr], m_lr, CALLING, 1, "panel", contigs=contigs)[0]
    assert out["tier"] == 2 and out["by_sample"][0]["tier"] == 2

    # Monotonicity of proof_failed: 15 pairs + 0 split = Tier 3; adding 1 short-overhang split STILL = Tier 3 (not Tier 5!)
    m_pairs = [locus("s1", 2, [], chr="chr2", start=900, stop=1400, fragments=15, unique=15, split=0, discordant=15)]
    out_p = rank_transfers([transfer(m_pairs, chr="chr2", virus="piggyBac", discordant=15, split=0)], m_pairs, CALLING, 1, "panel")[0]
    bp_so = {**point(1100, 1, donor=50, split=1), "reach": [22, 90]}
    m_pairs_so = [locus("s1", 3, [bp_so], chr="chr3", start=900, stop=1400, fragments=16, unique=16, split=1, discordant=15)]
    out_pso = rank_transfers([transfer(m_pairs_so, chr="chr3", virus="piggyBac", discordant=15, split=1)], m_pairs_so, CALLING, 1, "panel")[0]
    assert out_p["tier"] == 3 and out_pso["tier"] == 3


def test_l1_2_is_vector_contig_catches_negative_control_lab_vector_on_bp_and_votes():
    contigs = [
        {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719, "genes": [], "info": {}},
        {"name": "gnl|uv|AY599226.1:797-926", "label": "pUC18-mini-Tn7", "kind": "negative_control", "length": 130,
         "genes": [], "info": {"sub_kind": "lab_vector"}},
    ]
    # Transfer #7619 pattern: primary virus=HIV-1, but resolved bp is on negative_control+lab_vector with split=21
    bp_vec = {**point(1000, 21, donor=60, split=21), "donor_chrom": "gnl|uv|AY599226.1:797-926", "reach": [80, 80]}
    m1 = [locus("s1", 1, [bp_vec], chr="chr17", fragments=67, unique=67, split=21, discordant=10,
                viruses={"K03455.1": 24, "gnl|uv|AY599226.1:797-926": 43})]
    tr1 = transfer(m1, chr="chr17", virus="K03455.1", viruses={"K03455.1": 24, "gnl|uv|AY599226.1:797-926": 43},
                   breakpoint=bp_vec, joins=[bp_vec], discordant=10, split=21)
    r1 = rank_transfers([tr1], m1, CALLING, 1, "panel", contigs=contigs)[0]
    assert r1["is_vector"] is True and r1["tier"] == 5 and r1["virus"] == "gnl|uv|AY599226.1:797-926"
    assert "lab_vector" in {f["code"] for f in r1["flags"]}


def test_l1_14_short_n_heavy_donor_gate_and_pre_gate_sandwich():
    contigs = [
        {"name": "SHORT_N", "label": "DF000006143_mock", "kind": "foreign_euk_te", "length": 199, "n_bases": 68, "genes": [], "info": {}},
        {"name": "LONG_MASKED", "label": "S_cerevisiae_mt", "kind": "euk_microbe_diet", "length": 85779, "n_bases": 22061, "genes": [], "info": {}},
        {"name": "CLEAN_SHORT", "label": "CleanMITE", "kind": "foreign_euk_te", "length": 120, "n_bases": 0, "genes": [], "info": {}},
    ]
    bp = {**point(1000, 6, donor=50, split=6), "reach": [80, 80]}
    m_sn = [locus("s1", 1, [{**bp, "donor_chrom": "SHORT_N"}], chr="chr1", fragments=8, unique=8, split=6, discordant=2)]
    r_sn = rank_transfers([transfer(m_sn, chr="chr1", virus="SHORT_N", discordant=2, split=6)], m_sn, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_sn["short_n_donor"] is True and r_sn["tier"] == 5 and "short_n_donor" in {f["code"] for f in r_sn["flags"]}

    # Long human-masked contig (85.8 kb, 25.7% N) is NOT gated
    m_lm = [locus("s1", 2, [{**bp, "donor_chrom": "LONG_MASKED"}], chr="chr2", fragments=8, unique=8, split=6, discordant=2)]
    r_lm = rank_transfers([transfer(m_lm, chr="chr2", virus="LONG_MASKED", discordant=2, split=6)], m_lm, CALLING, 1, "panel", contigs=contigs)[0]
    assert not r_lm.get("short_n_donor") and r_lm["tier"] == 2

    # Clean 0-N short contig is NOT gated
    m_cs = [locus("s1", 3, [{**bp, "donor_chrom": "CLEAN_SHORT"}], chr="chr3", fragments=8, unique=8, split=6, discordant=2)]
    r_cs = rank_transfers([transfer(m_cs, chr="chr3", virus="CLEAN_SHORT", discordant=2, split=6)], m_cs, CALLING, 1, "panel", contigs=contigs)[0]
    assert not r_cs.get("short_n_donor") and r_cs["tier"] == 2

    # Sandwich L>R enclosing [start, stop] with discordant=1 and <5 fragments must NOT be over-promoted to held=2
    j_l = {**point(1040, 3, donor=200, split=3, flank="L", orientation="+"), "donor_chrom": "LONG_MASKED", "reach": [80, 80]}
    j_r = {**point(1000, 3, donor=160, split=3, flank="R", orientation="+"), "donor_chrom": "LONG_MASKED", "reach": [80, 80]}
    m_sw = [locus("s1", 4, [j_l, j_r], chr="chr4", start=1000, stop=1040, fragments=6, unique=6, split=6, discordant=1)]
    r_sw = rank_transfers([transfer(m_sw, chr="chr4", start=1000, stop=1040, virus="LONG_MASKED", discordant=1, split=6)], m_sw, CALLING, 1, "panel", contigs=contigs)[0]
    assert r_sw["tier"] == 3 and "held" not in r_sw


def test_v4_automated_two_axis_rules():
    from wallaby.rank import (
        TIER_SCHEMA, binom_sf, clipped_mol_counts, ev_grade_of, eval_disp,
        legacy_tier, sample_host_cov, sample_read_len,
    )
    from wallaby.significance import log10_cohort
    import math
    assert TIER_SCHEMA == 6
    # 1. Exact log10_cohort and overflow-safe binom_sf
    assert abs(log10_cohort(-2.0, 62, 1) - (-2.0 + math.log10(62))) < 1e-9
    assert abs(log10_cohort(-2.0, 667, 2) - (-2.0 + math.log10(667 * 666 // 2))) < 1e-9
    assert 0.0 <= binom_sf(1500, 3000, 0.5) <= 1.0
    assert binom_sf(6, 6, 1.3 / 2.3) < 0.05 and binom_sf(5, 5, 1.3 / 2.3) >= 0.05
    # 2. sample_read_len ignores insert_peak=1 and falls back to 150
    assert sample_read_len({"insert_peak": 1, "quality": [{"points": [[100, 35], [101, 34]]}]}) == 101
    assert sample_read_len({"insert_peak": 1, "quality": []}) == 150
    assert abs(sample_host_cov({"sequenced": 10_000_000, "quality": [{"points": [[150, 35]]}]}) - (10_000_000 * 300 / 3.1e9)) < 1e-6
    # 3. Guarded legacy_tier
    assert legacy_tier("P1", "pass", []) == 1
    assert legacy_tier("P3", "sub_threshold", ["within_chance"]) == 4
    assert legacy_tier("P4", "sub_threshold", []) == 5  # empty disp_reasons guarded!
    assert legacy_tier("P4", "sub_threshold", ["near_overhang_28_34"]) == 5
    # 4. Pass · P4 == 0 invariant (clean P4 always routes to sub_threshold)
    d, rs = eval_disp("P4", {})
    assert d == "sub_threshold" and rs == ["unproven_sparse"]
    # 5. Literal UNIQUE = 2 in clipped_mol_counts (ignores JUNCTION = 1 only rows!)
    j_only = [1, "r0", [[100, 129, 20, 20, "+"]], [[10, 80, 0, 0, "+"]], 1]  # JUNCTION=1, NOT UNIQUE=2
    u_rows = [[0, f"u{i}", [[100 + i * 20, 129 + i * 20, 20, 20, "+"]], [[10 + i * 20, 80 + i * 20, 0, 0, "+"]], UNIQUE] for i in range(4)]
    km, nm, ok = clipped_mol_counts([{"sample": "S1", "detail": [j_only, *u_rows]}])
    assert ok and (km, nm) == (4, 4)
    # 6. P1a vs P1b & origin_tag length-normalized viral_episome_risk
    g_nhej, s_nhej, _ = ev_grade_of({**point(100, 5, donor=10, split=5), "reach": [80, 80], "microhomology": 2}, 5, 5, 3, True, CALLING,
                                    canonical_scar=False, mol_clip_frac=0.05, left_right_gap=19)
    assert (g_nhej, s_nhej) == ("P1", "P1b")
    g_int, s_int, _ = ev_grade_of({**point(100, 5, donor=10, split=5), "reach": [80, 80], "microhomology": 2}, 5, 5, 3, True, CALLING,
                                  canonical_scar=False, mol_clip_frac=0.25, left_right_gap=19)
    assert (g_int, s_int) == ("P2", "P2")
    contigs = [
        {"name": "HPV18", "label": "HPV18", "kind": "virus", "length": 7857, "genes": [], "info": {}},
        {"name": "HAdV5", "label": "HAdV5", "kind": "virus", "length": 35938, "genes": [], "info": {}},
    ]
    bp_v = {**point(1000, 6, donor=50, split=6), "reach": [80, 80]}
    m_hpv = [locus("s1", 1, [{**bp_v, "donor_chrom": "HPV18"}], chr="chr8", fragments=8, unique=8, split=6, discordant=2)]
    m_adv = [locus("s1", 2, [{**bp_v, "donor_chrom": "HAdV5"}], chr="chr9", fragments=8, unique=8, split=6, discordant=2)]
    noise_v = {"alone": {"s1": 10}, "genome": 3.1e9, "reach": 450, "strong": {"s1": {"HPV18": 10000, "HAdV5": 1500}}}
    smeta = {"s1": {"stage": "done", "sequenced": 50_000_000, "quality": [{"points": [[150, 35]]}]}}
    res_v = rank_transfers(
        [transfer(m_hpv, chr="chr8", virus="HPV18", discordant=2, split=6),
         transfer(m_adv, chr="chr9", virus="HAdV5", discordant=2, split=6)],
        m_hpv + m_adv, CALLING, 1, "panel", noise=noise_v, contigs=contigs, sample_meta=smeta, n_done=1,
    )
    by_v = {t["virus"]: t for t in res_v}
    assert by_v["HPV18"]["origin_tag"] == "viral_episome_risk"  # ~191x cov!
    assert by_v["HAdV5"]["origin_tag"] == "viral_provirus"  # ~6.3x cov!
    # 7. Cross-study poly triggers only with >=3 distinct real studies (not missing study names!)
    bp_p = {**point(5000, 6, donor=50, split=6), "reach": [80, 80]}
    mp = [locus(f"p{i}", i, [bp_p], chr="chr10", fragments=8, unique=8, split=6, discordant=2, viruses={"HAdV5": 8}) for i in range(3)]
    tp = transfer(mp, chr="chr10", virus="HAdV5", discordant=6, split=18)
    r_poly = rank_transfers([tp], mp, CALLING, 3, "panel", contigs=contigs, sample_studies={"p0": "ST1", "p1": "ST2", "p2": "ST3"})[0]
    assert r_poly["disposition"] == "artifact" and "cross_study_poly" in r_poly["disp_reasons"]


def test_l3_2_l3_7_l3_10_l3_11_l3_16_loop3_backend_regressions():
    import wallaby.rank as rank_mod
    from wallaby.loci import best_join
    from wallaby.rank import donor_span_for

    # L3-16: dead helper removed
    assert not hasattr(rank_mod, "_study_key_for")

    # L3-2A: donor_span_for resolves each member locus independently (doesn't drop single-donor siblings)
    loc_multi = {"viruses": {"D1": 5, "D2": 2}, "donor_spans": {"D1": [190517, 190547], "D2": [10, 50]}, "donor": [10, 190547]}
    loc_single = {"viruses": {"D1": 10}, "donor": [164231, 190552]}
    assert donor_span_for({"virus": "D1", "donor": [10, 190552]}, [loc_multi, loc_single], "D1", 200000) == [164231, 190552]

    # L3-2B: foreign single-donor locus with 5-element detail tuples never overflows target contig
    loc_target = {"viruses": {"SHORT": 4}, "donor": [111, 180], "detail": [[0, "r1", [[100, 150, 0, 0, "+"]], [[111, 180, 0, 0, "+"]], UNIQUE]]}
    loc_foreign = {"viruses": {"LONG": 4}, "donor": [128, 544], "detail": [[0, "r2", [[100, 150, 0, 0, "+"]], [[128, 544, 0, 0, "+"]], UNIQUE]]}
    assert donor_span_for({"virus": "SHORT", "donor": [111, 544]}, [loc_target, loc_foreign], "SHORT", 199) == [111, 180]

    # L3-7: is_vector without lab_tool_risk still gets origin_tag="lab_tool"
    contigs = [
        {"name": "L09137.2", "label": "pUC_vec", "kind": "negative_control", "length": 3000, "genes": [], "info": {"sub_kind": "lab_vector"}},
        {"name": "NC_032096.1", "label": "DonorX", "kind": "virus", "length": 15000, "genes": [], "info": {}},
    ]
    bp_v = {**point(1000, 6, donor=50, split=6), "donor_chrom": "L09137.2", "reach": [80, 80]}
    mv = [locus("s1", 1, [bp_v], chr="chr1", fragments=8, unique=8, split=6, discordant=2, viruses={"L09137.2": 8})]
    rv = rank_transfers([transfer(mv, chr="chr1", virus="L09137.2", discordant=2, split=6)], mv, CALLING, 1, "panel", contigs=contigs)[0]
    assert rv["is_vector"] is True and rv["origin_tag"] == "lab_tool"

    # L3-10: best_join prefers proven split join (split>=2 within merge_gap) over unresolved clipped pileup
    cut_pt = {"recipient": 24001346, "donor": None, "flank": "L", "orientation": None, "reads": 31, "split": 0, "clipped": 31, "fragments": 31, "reach": None}
    prov_pt = {"recipient": 24001277, "donor": 500, "donor_chrom": "NC_032096.1", "flank": "R", "orientation": "+", "reads": 15, "split": 15, "clipped": 0, "fragments": 15, "reach": [70, 125], "microhomology": 0}
    picked = best_join([cut_pt, prov_pt], CALLING)
    assert picked["donor"] == 500 and picked["split"] == 15
    ml = [locus("s1", 2, [cut_pt, prov_pt], chr="chr2", start=24001200, stop=24001400, fragments=40, unique=40, split=15, discordant=4, viruses={"NC_032096.1": 40})]
    tr_u = transfer(ml, chr="chr2", start=24001200, stop=24001400, virus="NC_032096.1", discordant=4, split=15, breakpoint=cut_pt, joins=[cut_pt, prov_pt])
    ru = rank_transfers([tr_u], ml, CALLING, 1, "panel", contigs=contigs)[0]
    assert ru["breakpoint"]["donor"] == 500 and ru["ev_grade"] == "P2"

    # L3-11: per_sample parity for short_donor_footprint + donor_weak_only + unrounded raw_log10_e
    bp_sd = {**point(2000, 6, donor=50, split=6), "donor_chrom": "NC_032096.1", "reach": [80, 80]}
    msd = [locus("s1", 3, [bp_sd], chr="chr3", start=1900, stop=2100, fragments=8, unique=8, split=6, discordant=2,
                 viruses={"NC_032096.1": 8}, donor=[40, 65], max_dmatch=25)]
    rsd = rank_transfers([transfer(msd, chr="chr3", virus="NC_032096.1", discordant=2, split=6)], msd, CALLING, 1, "panel", contigs=contigs)[0]
    assert rsd["tier"] == 5 and rsd["by_sample"][0]["tier"] == 5


def test_l4_6_transposon_virus_guard_and_is630_bacterial_is():
    from wallaby.transposon import family_of

    # Non-retroviral virus contigs must NOT falsely match LINE, LTR retrotransposon, or Chlamydia TE
    assert family_of("NC_077839.1", "Mammalian orthoreovirus 3 Dearing strain T3D segment L1", kind="virus") is None
    assert family_of("NC_038521.1", "Eidolon helvum papillomavirus type 1 E6, L2", kind="virus") is None
    assert family_of("NC_076185.1", "Canine protoparvovirus strain ITA/2015/297", kind="virus") is None
    assert family_of("NC_001741.1", "phage_Chp1", {"Description": "Chlamydia phage 1"}, kind="virus") is None
    # Legitimate retroviruses and phages remain classified under kind="virus"
    assert family_of("K03455.1", "HIV-1", kind="virus")["class"] == "retrovirus"
    assert family_of("NC_000929.1", "phage_mu", kind="virus")["class"] == "transposable phage"
    # IS630 is classified as bacterial IS, not eukaryotic DNA transposon
    is630 = family_of("ISRjo2_IS630_unknown")
    assert is630["family"] == "IS630" and is630["class"] == "bacterial IS"


def test_l7_3_locus_max_dmatch_per_contig_and_legacy_cap_after_detail_pruned():
    from wallaby.rank import locus_max_dmatch

    # 1. Explicit max_dmatch_by_chrom isolates co-donor 31 bp from 151 bp sibling contig
    m_by_chrom = [{
        "viruses": {"DF007625749": 3, "NC_009333.1": 8},
        "donor_spans": {"DF007625749": [10, 40], "NC_009333.1": [100, 250]},
        "max_dmatch": 151,
        "max_dmatch_by_chrom": {"DF007625749": 31, "NC_009333.1": 151},
    }]
    assert locus_max_dmatch(m_by_chrom, "DF007625749") == (31, True)
    assert locus_max_dmatch(m_by_chrom, "NC_009333.1") == (151, True)

    # 2. Legacy locus lacking max_dmatch_by_chrom caps scalar by donor_spans[donor_chrom] length
    #    and skips sibling loci whose donor_spans/viruses exclude donor_chrom
    m_legacy = [
        {"viruses": {"IS1221A": 2, "NC_009333.1": 5}, "donor_spans": {"IS1221A": [100, 134], "NC_009333.1": [1, 151]}, "max_dmatch": 151},
        {"viruses": {"NC_009333.1": 10}, "donor_spans": {"NC_009333.1": [1, 200]}, "max_dmatch": 151},
    ]
    assert locus_max_dmatch(m_legacy, "IS1221A") == (35, True)
    assert locus_max_dmatch([m_legacy[1]], "IS1221A") == (0, False)


def test_l8_2_l8_3_l8_4_chimeric_vector_poly_by_sample_and_all_resolved_index_hop():
    contigs = [
        {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719, "genes": [], "info": {}},
        {"name": "L09137.2", "label": "pUC19", "kind": "negative_control", "length": 2686, "genes": [], "info": {"sub_kind": "lab_vector"}},
        {"name": "U55762.1", "label": "pEGFP-N1", "kind": "negative_control", "length": 4733, "genes": [], "info": {"sub_kind": "lab_vector"}},
        {"name": "HAdV5", "label": "hadv5", "kind": "virus", "length": 35938, "genes": [], "info": {}},
    ]

    # L8-2A: Secondary resolved split>=2 join hits vector (pUC19) -> is_vector=True + swaps virus to L09137.2
    bp_hiv = {**point(1000, 10, donor=9085, split=3, flank="L"), "donor_chrom": "K03455.1", "reach": [80, 80]}
    bp_puc = {**point(1020, 6, donor=308, split=3, flank="R"), "donor_chrom": "L09137.2", "reach": [80, 80]}
    m1 = [locus("s1", 1, [bp_hiv, bp_puc], chr="chr1", start=800, stop=1200, fragments=20, unique=20, split=6, discordant=4,
                viruses={"K03455.1": 15, "L09137.2": 5})]
    r1 = rank_transfers([transfer(m1, chr="chr1", virus="K03455.1", discordant=4, split=6, breakpoint=bp_hiv, joins=[bp_hiv, bp_puc])],
                        m1, CALLING, 1, "panel", contigs=contigs)[0]
    assert r1["is_vector"] is True and r1["disposition"] == "control" and r1["tier"] == 5 and r1["virus"] == "L09137.2"

    # L8-2B: >=35% vector votes & >=5 even when non_vec_top > vec_votes (e.g. 15/38 = 39.5%) -> is_vector=True
    bp_h3 = {**point(2000, 5, donor=634, split=2, flank="R"), "donor_chrom": "K03455.1", "reach": [80, 80]}
    m2 = [locus("s1", 2, [bp_h3], chr="chr2", start=1800, stop=2200, fragments=38, unique=38, split=2, discordant=6,
                viruses={"K03455.1": 23, "U55762.1": 15})]
    r2 = rank_transfers([transfer(m2, chr="chr2", virus="K03455.1", discordant=6, split=2)], m2, CALLING, 1, "panel", contigs=contigs)[0]
    assert r2["is_vector"] is True and r2["tier"] == 5 and r2["virus"] == "U55762.1"

    # L8-2C: Clean HIV-1 with 1/11 (9.1%) incidental vector vote stays Pass (no FP)
    bp_clean = {**point(3000, 8, donor=1, split=6, flank="L"), "donor_chrom": "K03455.1", "reach": [80, 80]}
    m3 = [locus("s1", 3, [bp_clean], chr="chr3", start=2800, stop=3200, fragments=11, unique=11, split=6, discordant=3,
                viruses={"K03455.1": 10, "U55762.1": 1})]
    r3 = rank_transfers([transfer(m3, chr="chr3", virus="K03455.1", discordant=3, split=6)], m3, CALLING, 1, "panel", contigs=contigs)[0]
    assert not r3.get("is_vector") and r3["disposition"] == "pass" and r3["tier"] < 5

    # L8-3: cross_study_poly propagates Tier 5 into every by_sample row (no non-T5 leak)
    bp_p = {**point(5000, 6, donor=50, split=6), "donor_chrom": "HAdV5", "reach": [80, 80]}
    mp = [locus(f"p{i}", i, [bp_p], chr="chr10", fragments=8, unique=8, split=6, discordant=2, viruses={"HAdV5": 8}) for i in range(3)]
    tp = transfer(mp, chr="chr10", virus="HAdV5", discordant=6, split=18)
    r_poly = rank_transfers([tp], mp, CALLING, 3, "panel", contigs=contigs, sample_studies={"p0": "ST1", "p1": "ST2", "p2": "ST3"})[0]
    assert r_poly["tier"] == 5 and all(row["tier"] == 5 for row in r_poly["by_sample"])

    # L8-4: Donor whose best_join is unresolved still indexes its secondary resolved point into study_joins
    # and vetoes a >=10x lower hopped sample in the same study (even with missing instrument on one side),
    # while NOT vetoing a sample sequenced on a different explicit instrument.
    unres_hi = {"recipient": 8000, "donor": None, "flank": "L", "orientation": None, "reads": 200, "split": 0, "clipped": 200, "fragments": 200, "reach": None}
    sec_res = {**point(8050, 1, donor=500, split=1, flank="R"), "donor_chrom": "HAdV5", "reach": [80, 80]}
    hop_pt = {**point(8052, 4, donor=500, split=4, flank="R"), "donor_chrom": "HAdV5", "reach": [80, 80]}
    loc_hi = locus("s_hi", 10, [unres_hi, sec_res], chr="chr8", start=7900, stop=8200, fragments=200, unique=200, split=1, discordant=50, viruses={"HAdV5": 200})
    loc_hop = locus("s_hop", 11, [hop_pt], chr="chr8", start=7900, stop=8200, fragments=5, unique=5, split=4, discordant=2, viruses={"HAdV5": 5})
    loc_diff_inst = locus("s_other", 12, [hop_pt], chr="chr8", start=7900, stop=8200, fragments=5, unique=5, split=4, discordant=2, viruses={"HAdV5": 5})
    t_hi = transfer([loc_hi], chr="chr8", start=7900, stop=8200, virus="HAdV5", discordant=50, split=1, breakpoint=unres_hi, joins=[unres_hi, sec_res])
    t_hop = transfer([loc_hop], chr="chr8", start=7900, stop=8200, virus="HAdV5", discordant=2, split=4, breakpoint=hop_pt, joins=[hop_pt])
    t_diff = transfer([loc_diff_inst], chr="chr8", start=7900, stop=8200, virus="HAdV5", discordant=2, split=4, breakpoint=hop_pt, joins=[hop_pt])
    ranked = rank_transfers(
        [t_hi, t_hop, t_diff], [loc_hi, loc_hop, loc_diff_inst], CALLING, 3, "panel", contigs=contigs,
        sample_studies={"s_hi": "ST_A", "s_hop": "ST_A", "s_other": "ST_A"},
        sample_meta={
            "s_hi": {"donor_id": "D1", "instrument": "NovaSeq 6000"},
            "s_hop": {"donor_id": "D2", "instrument": ""},  # missing instrument falls back to study-wide match
            "s_other": {"donor_id": "D3", "instrument": "HiSeq 2500"},  # different explicit instrument: NOT hopped
        },
    )
    by_s = {r["samples"][0]: r for r in ranked}
    assert by_s["s_hop"].get("index_hop_veto") is True and by_s["s_hop"]["tier"] == 5
    assert not by_s["s_other"].get("index_hop_veto") and by_s["s_other"]["tier"] < 5


def test_lr_1mol_short_donor_within_chance_and_prefix_alias_labels():
    from wallaby.rank import explain
    from wallaby.results import _canonicalize_locus

    contigs = [{"name": "NC_003977.2", "label": "Hepatitis B virus", "kind": "virus", "length": 3182, "genes": [], "info": {}}]
    # 60 bp 1-mol HiFi call with no dmatch must NOT trigger short_donor_fp or SR within_chance
    bp = {**point(5000, 1, donor=100, split=1, flank="L"), "donor_chrom": "NC_003977.2", "reach": [800, 60]}
    bp_r = {**point(5001, 1, donor=159, split=1, flank="R"), "donor_chrom": "NC_003977.2", "reach": [800, 60]}
    loc = locus("H1", 1, [bp, bp_r], chr="chr1", start=4950, stop=5051, fragments=1, unique=1, split=1, discordant=0,
                viruses={"NC_003977.2": 1}, source="longread", donor=[100, 159],
                meth={"n_span": 1, "platform": "hifi", "min_flank": 800, "min_mapq": 60, "local_depth": 20, "host_delta": 0})
    tr = transfer([loc], chr="chr1", start=4950, stop=5051, virus="NC_003977.2", discordant=0, split=1, source="longread",
                  breakpoint=bp, joins=[bp, bp_r], meth=loc["meth"])
    noise = {"alone": {"H1": 5000}, "genome": 3e9, "reach": 200}
    ranked = rank_transfers([tr], [loc], CALLING, 1, "panel", contigs=contigs, noise=noise)[0]
    assert ranked["ev_grade"] == "P2" and ranked["disposition"] == "pass"
    assert "within_chance" not in (ranked.get("disp_reasons") or [])
    assert "short_donor_footprint" not in (ranked.get("disp_reasons") or [])

    # Single-junction 1-read soft-clip must NOT be promoted to P2 Pass via single_mol_base
    loc_sj = locus("H1", 2, [bp], chr="chr2", start=4950, stop=5050, fragments=1, unique=1, split=1, discordant=0,
                   viruses={"NC_003977.2": 1}, source="longread", donor=[100, 1111],
                   meth={"n_span": 1, "platform": "hifi", "min_flank": 800, "min_mapq": 60, "local_depth": 20, "junction_type": "single_junction"})
    tr_sj = transfer([loc_sj], chr="chr2", start=4950, stop=5050, virus="NC_003977.2", discordant=0, split=1, source="longread",
                     breakpoint=bp, joins=[bp], meth=loc_sj["meth"])
    r_sj = rank_transfers([tr_sj], [loc_sj], CALLING, 1, "panel", contigs=contigs, noise=noise)[0]
    assert r_sj["ev_grade"] != "P2" and r_sj["disposition"] != "pass"
    assert "within_chance" not in (r_sj.get("disp_reasons") or [])

    # Prefix-stripped label lookup in explain() and donor aliasing in _canonicalize_locus()
    why = explain(
        {**tr_sj, "virus": "VIRAL|NC_003977.2", "breakpoint": {**bp, "donor_chrom": "VIRAL|NC_003977.2"}, "both_flanks": False, "n_samples": 1, "resolved": True},
        1, "donor", labels={"NC_003977.2": "Hepatitis B virus"},
    )
    assert any("Hepatitis B virus" in line for line in why)
    canon_loc = _canonicalize_locus(
        {"virus": "VIRAL|NC_001802.1", "viruses": {"VIRAL|NC_001802.1": 2}, "donor": [100, 200],
         "breakpoints": [{"donor_chrom": "VIRAL|NC_001802.1", "donor": 100}]},
        {"NC_001802.1": "K03455.1"}, {"NC_001802.1": 454},
    )
    assert canon_loc["virus"] == "K03455.1"
    assert canon_loc["donor"] == [554, 654]
    assert canon_loc["breakpoints"][0]["donor_chrom"] == "K03455.1" and canon_loc["breakpoints"][0]["donor"] == 554


def test_single_junction_2read_capped_at_p2_and_explain_strips_prefixes():
    from wallaby.rank import explain
    contigs = [{"name": "NC_003977.2", "label": "Hepatitis B virus", "kind": "virus", "length": 3182, "genes": [], "info": {}}]
    bp = {**point(5000, 2, donor=100, split=2, flank="L"), "donor_chrom": "NC_003977.2", "reach": [800, 484]}
    loc = locus("O1", 1, [bp], chr="chr1", start=4950, stop=5050, fragments=2, unique=2, split=2, discordant=0,
                viruses={"NC_003977.2": 2}, source="longread", donor=[100, 583],
                meth={"n_span": 2, "platform": "ont", "min_flank": 800, "min_mapq": 60, "local_depth": 20, "junction_type": "single_junction"})
    tr = transfer([loc], chr="chr1", start=4950, stop=5050, virus="NC_003977.2", discordant=0, split=2, source="longread",
                  breakpoint=bp, joins=[bp], meth=loc["meth"])
    ranked = rank_transfers([tr], [loc], CALLING, 1, "screen_v5", contigs=contigs)[0]
    assert ranked["ev_grade"] == "P2" and ranked["disposition"] == "pass" and ranked["by_sample"][0]["tier"] == 2

    # Unlisted VIRAL| / SENTINEL_*| accessions show bare accession instead of multi-kingdom dataset title
    why_v = explain(
        {**ranked, "virus": "VIRAL|NC_019931.1", "breakpoint": {**bp, "donor_chrom": "VIRAL|NC_019931.1"}, "both_flanks": False, "n_samples": 1, "resolved": True},
        1, "screen_v5", labels={"NC_003977.2": "Hepatitis B virus"},
    )
    assert any("NC_019931.1" in line and "screen_v5" not in line for line in why_v)
    why_s = explain(
        {**ranked, "virus": "SENTINEL_rat|NC_001665.2", "breakpoint": {**bp, "donor_chrom": "SENTINEL_rat|NC_001665.2"}, "both_flanks": False, "n_samples": 1, "resolved": True},
        1, "screen_v5", labels={"NC_003977.2": "Hepatitis B virus"},
    )
    assert any("NC_001665.2" in line and "screen_v5" not in line for line in why_s)


def test_l2_sa_complex_capped_below_p1_and_proof_flags_bounded():
    from wallaby.rank import _proof_flags

    # 1. sa_complex translocation (2-read ONT) must be capped below P1
    contigs = [{"name": "NC_003977.2", "label": "Hepatitis B virus", "kind": "virus", "length": 3182, "genes": [], "info": {}}]
    bp = {**point(5000, 2, donor=100, split=2, flank="L"), "donor_chrom": "NC_003977.2", "reach": [800, 484]}
    loc_tx = locus(
        "O1", 1, [bp], chr="chr1", start=4950, stop=5050, fragments=2, unique=2, split=2, discordant=0,
        viruses={"NC_003977.2": 2}, source="longread", donor=[100, 583],
        meth={"n_span": 2, "platform": "ont", "min_flank": 800, "min_mapq": 60, "local_depth": 20, "sv_type": "translocation"},
    )
    tr_tx = transfer([loc_tx], chr="chr1", start=4950, stop=5050, virus="NC_003977.2", discordant=0, split=2, source="longread",
                     breakpoint=bp, joins=[bp], meth=loc_tx["meth"])
    ranked_tx = rank_transfers([tr_tx], [loc_tx], CALLING, 1, "screen_v5", contigs=contigs)[0]
    assert ranked_tx["ev_grade"] == "P2" and ranked_tx["by_sample"][0]["tier"] == 2

    # 2. _proof_flags near_overhang_28_34 is bounded to 28 <= reach[0] <= 34
    pt_mh = {"donor": 10, "split": 2, "reach": [40, 40], "microhomology": 15}
    flags = _proof_flags(pt_mh, 0, 0, CALLING)
    assert flags["near_overhang_28_34"] is False and flags["short_clear_span"] is True
    pt_28 = {"donor": 10, "split": 2, "reach": [30, 30], "microhomology": 0}
    assert _proof_flags(pt_28, 0, 0, CALLING)["near_overhang_28_34"] is True


def test_rank_transfers_matches_aliased_lr_donor_with_aliases():
    aliases = {"AC_000003.1": "NC_001734.1"}
    contigs = [{"name": "NC_001734.1", "label": "HAdV-5 alias canon", "kind": "virus", "length": 35000, "genes": [], "info": {}}]
    bp_sr = {**point(5000, 2, donor=100, split=2, flank="L"), "donor_chrom": "NC_001734.1", "reach": [70, 70]}
    bp_lr = {**point(5000, 2, donor=100, split=2, flank="L"), "donor_chrom": "AC_000003.1", "reach": [800, 800]}
    l_sr = locus("SR1", 1, [bp_sr], chr="chr1", start=4950, stop=5050, fragments=2, unique=2, split=2, discordant=0, viruses={"NC_001734.1": 2})
    l_lr = locus(
        "LR1", 2, [bp_lr], chr="chr1", start=4950, stop=5050, fragments=2, unique=2, split=2, discordant=0,
        viruses={"AC_000003.1": 2}, source="longread", donor=[100, 900],
        meth={"n_span": 2, "platform": "hifi", "min_flank": 800, "min_mapq": 60, "local_depth": 10},
    )
    tr = transfer([l_sr, l_lr], chr="chr1", start=4950, stop=5050, virus="NC_001734.1", discordant=0, split=4,
                  breakpoint=bp_sr, joins=[bp_sr], meth=dict(l_lr["meth"]))
    # Without aliases, aliased LR donor misses and downgrades below P1
    r_no_alias = rank_transfers([dict(tr)], [l_sr, l_lr], CALLING, 2, "screen_v5", contigs=contigs)[0]
    assert r_no_alias["ev_grade"] != "P1"
    # With aliases, aliased LR donor matches canonical NC_001734.1 and grades P1
    r_with_alias = rank_transfers([dict(tr)], [l_sr, l_lr], CALLING, 2, "screen_v5", contigs=contigs, aliases=aliases)[0]
    assert r_with_alias["ev_grade"] == "P1"
    by_s = {row["sample"]: row for row in r_with_alias["by_sample"]}
    assert by_s["LR1"]["tier"] == 1






