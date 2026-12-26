"""Checks the chance model against figures worked out by hand."""
import math

import pytest

from wallaby.significance import chain_reach, chance_reads, describe, log10_chains, log10_joint, needed, shortest_stretch

HUMAN = 3.1e9


def test_more_noise_asks_for_more_fragments_but_only_slowly():
    reach = chain_reach(300)
    counts = [needed(alone, HUMAN, reach) for alone in (1, 100, 300, 1000, 10_000, 100_000, 1_000_000)]
    assert counts == [2, 2, 2, 3, 3, 5, 10]


def test_two_fragments_in_a_quiet_sample_are_not_chance():
    assert 10 ** log10_chains(2, 100, HUMAN, 450) == pytest.approx(1.45e-3, rel=0.02)  # one place in 700 genomes
    assert 10 ** log10_chains(2, 3000, HUMAN, 450) > 1  # in a noisy sample such a pair turns up by chance


def test_one_fragment_is_never_better_than_chance():
    assert log10_chains(1, 100, HUMAN, 450) > 0


def test_several_samples_multiply_their_chances():
    one = log10_joint([(2, 100)], HUMAN, 450)
    two = log10_joint([(2, 100), (2, 100)], HUMAN, 450)
    assert two < one - 6
    assert log10_joint([(2, 100)], HUMAN, 450) == pytest.approx(log10_chains(2, 100, HUMAN, 450), abs=0.1)


def test_a_short_stretch_matching_the_donor_is_chance_in_a_whole_genome_sample():
    assert chance_reads(20, 600e6, 9181) == pytest.approx(20, rel=0.02)  # 20 bases in 600 million reads: about 20 reads
    assert shortest_stretch(600e6, 9181) == 25
    assert shortest_stretch(20e6, 9181) == 22


def test_the_chance_as_words():
    assert describe(-3.0) == "about 1 in 1,000"
    assert describe(-40.4) == "about 1 in 10^40"
    assert describe(-1500) == "less than 1 in 10^300"
    assert describe(0.2) == "no better than chance"


def test_the_formula_agrees_with_fragments_thrown_at_random():
    """Throws fragments at a small genome many times and counts the chains: the mean must be the expected number."""
    import numpy as np
    genome, count, reach, replicates = 2e7, 3000, 450, 300
    rng = np.random.default_rng(1)
    seen = {2: 0, 3: 0, 4: 0}
    for _ in range(replicates):
        points = np.sort(rng.random(count) * genome)
        breaks = np.flatnonzero(np.diff(points) > reach) + 1
        sizes = np.diff(np.concatenate(([0], breaks, [count])))
        for need in seen:
            seen[need] += int((sizes >= need).sum())
    for need, total in seen.items():
        expected = 10 ** log10_chains(need, count, genome, reach)
        assert total / replicates == pytest.approx(expected, rel=0.15), need


def test_log10_joint_matches_chains_and_includes_poisson_decay():
    # [C9] Single-sample delegates exactly to log10_chains even at extreme noise
    for alone, k in ((1e7, 10), (1e8, 10), (1e9, 1)):
        assert log10_joint([(k, alone)], HUMAN, 450) == pytest.approx(log10_chains(k, alone, HUMAN, 450), rel=1e-12)
    # Multi-sample includes -rate * reach / LN10 per sample (never stays near +6.84 at alone=1e9)
    assert log10_joint([(1, 1e9), (1, 1e9)], HUMAN, 450) < -100
