"""How much evidence a call needs: runs the evidence step again on the stored alignments of a simulated dataset under many
settings and scores each against the planted truth.

    python tools/sweep_filters.py WORK/samples/DATASET SIMULATED_FOLDER

The scan and the alignment are not repeated, so each setting takes seconds. It prints, for each setting, the loci and transfers
found, how many are real (within reach of a planted site) and how many are not, by tier, and how much of the planted
evidence was recovered. One setting is changed at a time from the defaults.
"""
import json
import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from wallaby.evidence import Rules, read_evidence  # noqa: E402
from wallaby.loci import Calling, alone_fragments, find_loci  # noqa: E402
from wallaby.pipeline import fasta_lengths  # noqa: E402
from wallaby.results import Findings, assemble  # noqa: E402
from wallaby.score import hits, read_fragments, score  # noqa: E402


def evidence_of(samples, rules):
    return {name: read_evidence(name, folder / "scan" / "donor_hits.bam", folder / "recipient" / "recipient_hits.bam", rules)
            for name, folder in samples.items()}


def run(samples, evidence, calling, truth, chromosomes, fragments):
    results = {}
    for name, (found, totals) in evidence.items():
        loci = find_loci(found, calling)
        totals = {**totals, "alone": alone_fragments(found, calling)}
        results[name] = {"name": name, "loci": loci, "totals": totals, "donor_pairs": 1, "quality": {"sequenced": 1}, "profile": {}}
    document = assemble(Findings(dataset="sweep", samples=list(samples), results=results, donor_name="donor",
                                 donor_length=truth["donor"]["length"], donor_genes=[], recipient_name="recipient",
                                 chromosomes=chromosomes, calling=calling))
    found = score(document, truth, fragments=fragments)
    sites = [site for site in truth["sites"] if any(site["expected_fragments"].get(name, 0) for name in samples)]
    false_loci = sum(1 for locus in document["loci"] if not any(hits(locus, site, 300) for site in sites))
    tiers = found["by_tier"]
    return {"loci": len(document["loci"]), "false_loci": false_loci, "transfers": found["transfers_called"],
            "wrong": found["transfers_wrong"], "t12_wrong": sum(row["wrong"] for tier, row in tiers.items() if int(tier) <= 2),
            "t12": sum(row["called"] for tier, row in tiers.items() if int(tier) <= 2), "site_recall": found["site_recall"],
            "fragments": found["fragments"]["all"]["recall"] if found["fragments"] else None,
            "split": found["fragments"]["split"]["recall"] if found["fragments"] else None,
            "alone": sum(each["totals"]["alone"] for each in results.values())}


def main():
    work, simulated = Path(sys.argv[1]), Path(sys.argv[2])
    truth = json.loads((simulated / "truth.json").read_text())
    table = simulated / "truth_fragments.tsv.gz"
    fragments = read_fragments(table) if table.exists() else None
    chromosomes = list(fasta_lengths(simulated / "recipient.fa").items())
    samples = {each.name: each for each in sorted(work.iterdir()) if (each / "scan" / "donor_hits.bam").exists()}
    base_rules, base_calling = Rules(), Calling(min_reads=1, min_fragments=1)
    print(f"{len(samples)} samples; {len(truth['sites'])} planted sites, 12 decoys; evidence is read again for each row\n")
    print(f"{'setting':<34} {'loci':>5} {'false':>5} {'alone':>6} {'xfers':>5} {'wrong':>5} {'t1-2':>5} {'t1-2 wrong':>10} {'sites':>6} {'frags':>6} {'split':>6}")

    def show(label, rules, calling, evidence):
        row = run(samples, evidence, calling, truth, chromosomes, fragments)
        print(f"{label:<34} {row['loci']:>5} {row['false_loci']:>5} {row['alone']:>6} {row['transfers']:>5} {row['wrong']:>5} {row['t12']:>5} "
              f"{row['t12_wrong']:>10} {row['site_recall']:>6} {row['fragments']:>6} {row['split']:>6}")

    evidence = evidence_of(samples, base_rules)
    print("-- fragments a locus needs (everything else at its default)")
    for need in (1, 2, 3, 4, 5, 8):
        show(f"min_fragments={need}", base_rules, replace(base_calling, min_fragments=need), evidence)
    print("-- reads (matched mates) a locus needs, with 1 fragment allowed")
    for need in (1, 3, 5):
        show(f"min_reads={need}", base_rules, replace(base_calling, min_reads=need), evidence)
    calling = Calling()  # the defaults of the engine from here on
    print("-- the significance level (the engine's defaults otherwise)")
    for alpha in (1.0, 0.05, 1e-4):
        show(f"alpha={alpha}", base_rules, replace(calling, alpha=alpha), evidence)
    for name, values in (("min_unique", (5, 10, 15, 20, 25, 30)), ("max_overlap", (0, 5, 10, 20, 30, 60)),
                         ("min_segment", (15, 20, 25, 30)), ("unique_mapq", (0, 10, 20, 30)), ("max_gap", (0, 5, 10))):
        print(f"-- {name} (a read's two matches), default {getattr(base_rules, name)}")
        for value in values:
            rules = replace(base_rules, **{name: value})
            show(f"{name}={value}", rules, calling, evidence_of(samples, rules))


if __name__ == "__main__":
    main()
