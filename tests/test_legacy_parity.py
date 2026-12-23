"""The new clustering gives the loci that the old R script gave, on the old pipeline's real output.

outputs/example holds what the old pipeline wrote for SRR5090597, human reads with HPV16 in them: the
BAM files of the pairs that cross, for each way a pair can cross, on the recipient and on the donor.
Clustering those pairs with the old script's settings has to give the rows of its table.
"""
import csv
from pathlib import Path

import pytest

pysam = pytest.importorskip("pysam")

from wallaby.evidence import KINDS, Evidence, mates_of, read_groups, start_of  # noqa: E402
from wallaby.loci import Calling, find_loci  # noqa: E402

EXAMPLE = Path(__file__).resolve().parent.parent / "outputs" / "example"


def example_evidence(sample, donor, recipient):
    """One Evidence per pair that the old pipeline kept, with the kind of the file it was found in."""
    found = []
    for kind in KINDS:
        donor_groups = dict(read_groups(EXAMPLE / f"{sample}-to-{donor}_{kind}_filtered.bam"))
        for name, group in read_groups(EXAMPLE / f"{sample}-to-{recipient}_{kind}_filtered.bam"):
            on_recipient, _ = mates_of(group)
            on_donor, _ = mates_of(donor_groups[name])
            primary = [each for mate in (*on_donor, *on_recipient) for each in mate if each.primary]
            found.append(Evidence(sample, name, kind, [], on_donor, on_recipient, True, True,
                                  tuple(sorted(start_of(each) for each in primary))))
    return found


@pytest.mark.skipif(not (EXAMPLE / "putative_insertion_table.csv").exists(), reason="the example output is not here")
def test_loci_match_the_old_table():
    with open(EXAMPLE / "putative_insertion_table.csv", newline="") as file:
        old = {(row["chr"], int(row["start"]), int(row["stop"])): (int(row["num_reads"]), int(row["num_crossings"]))
               for row in csv.DictReader(file) if row["chr"] != "<NA>"}
    assert len(old) == 4
    new = find_loci(example_evidence("SRR5090597", "hpv16", "UCSChg38"), Calling(min_reads=5, gap=0, min_fragments=1),
                    only_passing=False)
    found = {(each["chr"], each["start"], each["stop"]): (each["reads"], len(each["types"])) for each in new}
    assert found == old


@pytest.mark.skipif(not (EXAMPLE / "putative_insertion_table.csv").exists(), reason="the example output is not here")
def test_conversion_keeps_the_kinds_the_old_pipeline_chose():
    from collections import Counter

    from wallaby.evidence import Rules
    from wallaby.legacy import evidence_of
    found = evidence_of(EXAMPLE, "SRR5090597", "hpv16", "UCSChg38", Rules())
    assert Counter(each.kind for each in found) == {"1Md_1Mr": 563, "1Md_2Mr": 176, "2Md_1Mr": 50}
