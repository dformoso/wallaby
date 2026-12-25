"""Tests for wallaby.clonality diversity, strand balance, and allele-fraction tests."""
from wallaby.clonality import allele_fraction, binomial_two_sided_p, diversity_and_strand


def test_allele_fraction_classes():
    assert allele_fraction(15, 15)["clonality"] == "germline_like"
    assert allele_fraction(10, 40)["clonality"] == "clonal_somatic"
    assert allele_fraction(4, 96)["clonality"] == "subclonal"
    assert allele_fraction(2, 500)["clonality"] == "low_af_or_artifact"
    assert allele_fraction(0, 0)["vaf"] is None


def test_diversity_and_strand_balance():
    # 12 distinct fragments all on "+" strand => strongly strand-biased
    rows = [[0, f"r{i}", [[100 + i * 5, 200 + i * 5, 0, 0, "+"]], [[10 + i, 90 + i, 0, 0, "+"]], 2] for i in range(12)]
    res = diversity_and_strand(rows)
    assert res["distinct_human_starts"] == 12
    assert res["strand_biased"] is True
    assert res["strand_bias_p"] < 0.001
    # Duplicate row does not increase unique fragment count
    res_dup = diversity_and_strand(rows + [rows[0]])
    assert res_dup["distinct_human_starts"] == 12
    assert res_dup["dup_ratio"] > 1.0


def test_balanced_strands_not_flagged():
    assert binomial_two_sided_p(5, 10) > 0.9
