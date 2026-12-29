"""How likely the evidence for an insertion is to be chance, and how much of it is needed.

Two kinds of coincidence are told apart, because they need different remedies.

In one read. A read from the recipient whose end happens to match the donor for `a` bases looks like a junction. The donor is
small, so the chance per read end is 2 * donor length / 4**a, but a sample has hundreds of millions of reads: for a 9 kb donor and
300 million reads, an end of 20 matching bases turns up in about ten reads by chance, 22 bases in about one, 24 in 0.04. A
short stretch therefore says little on its own. What makes it count is that it is not alone: the coincidence has to happen again,
at the same base, in an independent fragment.

At one place. Fragments that cross between the two genomes but are not an insertion (a stretch of the recipient that resembles the
donor, a chimera made while the library was prepared) land here and there, one by one. If they landed at random, `k` of them
would meet in a chain (neighbours no more than `reach` bases apart, as loci are formed) in an expected number of places
    E(k) = G * lambda * exp(-lambda * reach) * q**(k - 1),     q = 1 - exp(-lambda * reach),
where G is the size of the genome and lambda the number of such fragments per base, which a sample shows itself in the fragments
that landed alone. E is the expected number of such places in the whole genome, so E below 0.05 is the usual five in a hundred.
The more of this noise a sample has (a culture full of unintegrated virus), the more fragments a place needs, but only as
the logarithm: 100 lone fragments ask for 2 at a place, 1,000 ask for 3, 100,000 for 4.

This tests chance only. A systematic artifact, such as the recipient resembling the donor at one place, piles up fragments
just like an insertion and is very "significant"; that is what the tiers, the cut-only rule and the cautions are for.
"""
import math

LN10 = math.log(10)
REACH = 150  # bases added to a locus's gap: reads of this length chain when their ends lie within the gap, and so do their starts


def chain_reach(gap):
    """How far apart the starts of two reads of one locus can be."""
    return gap + REACH


def log10_chains(fragments, alone, genome, reach):
    """log10 of the expected number of places where `fragments` or more unrelated fragments would chain by chance.

    `alone` is how many fragments of this sample landed alone (the measure of its noise) and `genome` the bases they could
    have landed on. A sample with none is treated as having one, so that the result stays finite.
    """
    rate = max(alone, 1) / genome
    q = -math.expm1(-rate * reach)
    return math.log10(genome * rate) - rate * reach / LN10 + (max(fragments, 1) - 1) * math.log10(q)


def log10_joint(counts, genome, reach):
    """log10 of the expected number of places where each of several samples would have such a chain by chance.

    `counts` is [(fragments, alone)] with one entry per sample. For one sample this is log10_chains, up to the usual
    approximation for small rates; for several the samples are independent, so their chances multiply.
    """
    if len(counts) == 1:
        return log10_chains(counts[0][0], counts[0][1], genome, reach)
    total = math.log10(genome / reach)
    for fragments, alone in counts:
        rate = max(alone, 1) / genome
        total += -rate * reach / LN10 + max(fragments, 1) * math.log10(-math.expm1(-rate * reach))
    return total


def log10_cohort(raw_log10_e, n_done, m=1):
    """Cohort-adjusted log10 expected count across `n_done` samples and `m` supporting samples: raw + log10(C(n_done, m))."""
    n_d = max(1, int(n_done or 1))
    m_i = max(1, min(int(m or 1), n_d))
    return raw_log10_e + math.log10(math.comb(n_d, m_i))


def needed(alone, genome, reach, alpha=0.05):
    """The fewest fragments at one place that chance is not likely to give in a sample with this much noise."""
    limit = math.log10(alpha)
    count = 2
    while log10_chains(count, alone, genome, reach) >= limit and count < 100:
        count += 1
    return count


def chance_reads(bases, reads, donor_length, ends=2):
    """Reads in which an end of `bases` bases would match the donor (either strand) by chance, among `reads` reads of other DNA."""
    return reads * ends * 2 * donor_length / 4.0 ** bases


def shortest_stretch(reads, donor_length, expected=0.05):
    """The fewest bases of one genome at the end of a read that chance gives in fewer than `expected` reads of a sample."""
    bases = 1
    while chance_reads(bases, reads, donor_length) >= expected:
        bases += 1
    return bases


def describe(log10_e):
    """The chance as words: "1 in 3 billion" or "less than 1 in 10^300"."""
    if log10_e >= 0:
        return "no better than chance"
    exponent = -log10_e
    if exponent > 300:
        return "less than 1 in 10^300"
    if exponent < 9:
        return f"about 1 in {10 ** exponent:,.0f}"
    return f"about 1 in 10^{exponent:.0f}"
