"""Reads what the old pipeline wrote, so that its results can be seen on the new page.

The old pipeline left, for each sample, the BAM files of the pairs that cross, one for each way of crossing
and for each genome, a MultiQC archive and a table of loci. The pairs are read back, sorted again by the
new rules, which also find the junctions, and the loci are called with the old script's settings.
"""
import csv
import json
import re
import zipfile
from collections import defaultdict
from pathlib import Path

import pysam

from .annotate import read_gene_track
from .evidence import KINDS, Rules, classify, mates_of, read_groups
from .loci import Calling, find_loci
from .results import Findings

NO_GENE = {"", "NA", "<NA>"}


def find_file(folder, pattern):
    return next(Path(folder).rglob(pattern), None)


def sizes(folder, genome):
    """[(name, length)] of a genome, from the header of any BAM file aligned to it."""
    bam = find_file(folder, f"*-to-{genome}_*_filtered.bam")
    if not bam:
        return []
    with pysam.AlignmentFile(str(bam), "rb", check_sq=False) as file:
        return list(zip(file.references, file.lengths))


def quality(folder, sample):
    """Read counts and mean quality along the read, from the MultiQC archive of a sample."""
    counts, lines = {}, []
    archive = find_file(folder, f"{sample}_multiqc_report_data.zip")
    if archive:
        with zipfile.ZipFile(archive) as file:
            name = next(name for name in file.namelist() if name.endswith("multiqc_data.json"))
            data = json.loads(file.read(name))
        for found, values in data["report_saved_raw_data"]["multiqc_fastqc"].items():
            counts["trimmed" if "trimmed" in found else "sequenced"] = int(values["Total Sequences"])
        for line in data["report_plot_data"]["fastqc_per_base_sequence_quality_plot"]["datasets"][0]:
            mate = int(re.search(r"_R?([12])[_.]", line["name"])[1])
            points = [[position, round(value, 1)] for position, value in line["data"]]
            lines.append({"mate": mate, "trimmed": "trimmed" in line["name"], "points": points})
    return {**counts, "quality": lines}


def collate(path):
    """The records of a BAM file by read name. The old pipeline's files are sorted by position, not by name."""
    groups = defaultdict(list)
    for _, group in read_groups(path):
        groups[group[0].query_name].extend(group)
    return groups


def evidence_of(folder, sample, donor, recipient, rules):
    """Evidence for each pair that the old pipeline kept for a sample."""
    found = []
    for kind in KINDS:
        on_donor = find_file(folder, f"{sample}-to-{donor}_{kind}_filtered.bam")
        on_recipient = find_file(folder, f"{sample}-to-{recipient}_{kind}_filtered.bam")
        if not on_donor or not on_recipient:
            continue
        donor_groups = collate(on_donor)
        for name, group in collate(on_recipient).items():
            if name not in donor_groups:
                continue
            donor_mates, _ = mates_of(donor_groups[name])
            recipient_mates, _ = mates_of(group)
            each = classify(sample, name, donor_mates, recipient_mates, True, rules, kind=kind)  # the old pipeline chose the kind
            if each:
                found.append(each)
    return found


def findings_from_old_folder(folder, calling=Calling(gap=0, min_reads=5, min_fragments=1)):
    """Findings for the results folder of an old run, with loci called by the old script's rule."""
    folder = Path(folder)
    donor, recipient = (folder / "donor_and_recipient.csv").read_text().strip().split(", ")
    with open(folder / "putative_insertion_table.csv", newline="") as file:
        table = list(csv.DictReader(file))
    genes = {(row["srr"], row["chr"], int(float(row["start"])), int(float(row["stop"]))): row["gene_name"]
             for row in table if row["chr"] not in NO_GENE}
    names = sorted({row["srr"] for row in table})
    rules, results = Rules(), {}
    for name in names:
        pairs = evidence_of(folder, name, donor, recipient, rules)
        loci = find_loci(pairs, calling, only_passing=False)
        for locus in loci:
            named = genes.get((name, locus["chr"], locus["start"], locus["stop"]), "")
            locus["genes"], locus["where"] = ("" if named in NO_GENE else named), ""
        results[name] = {"loci": loci, "quality": quality(folder, name), "donor_pairs": len(pairs),
                         "totals": {"crossing": sum(bool(each.kind) for each in pairs),
                                    "split": sum(bool(each.junctions) for each in pairs)}}
    donor_sizes = sizes(folder, donor)
    return Findings(
        dataset=folder.name, samples=names, results=results, donor_name=donor,
        donor_length=donor_sizes[0][1] if donor_sizes else 0, donor_genes=read_gene_track(folder / f"{donor}.gff"),
        recipient_name=recipient, chromosomes=sizes(folder, recipient), calling=calling,
        settings={"threads": 0, "memory_gb": 0, "aligner": "bwa (old pipeline)"},
        machine={"system": "results of the old pipeline"})
