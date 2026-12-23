"""Writes a dataset file (TOML) from a list of verified runs, in the order they should be downloaded.

    python tools/make_dataset.py verified.json datasets/hiv1_public_wgs.toml [--name hiv1_public_wgs] [--limit 40]

`verified.json` holds {"usable": [run, ...]}, where a run has `run`, `study`, `title`, `hiv_context`, `fastq_bytes` (one number per file),
`read_count`, `base_count` and optionally `cell_or_tissue`, `biosample`. The order is what makes results arrive early and the
disk stay small: runs most likely to hold junctions first (integration sites reported, then infected cells, then people with HIV,
then tumours), and within each group the smallest first, so that the first results come while the large samples are still on their way.
One run is kept for each biological sample (BioSample), the largest, so that technical replicates are not counted twice.
"""
import argparse
import json
from pathlib import Path

PRIORITY = {"integration_sites_reported": 0, "hiv_infected_cells": 1, "people_with_hiv": 2, "hiv_related_tumour": 3, "unclear": 4}


def pairs_of(run):
    """Read pairs: ENA counts the spots of a paired run, which are pairs, unless the bases per count look like single reads."""
    count, bases = run.get("read_count") or 0, run.get("base_count") or 0
    if count and bases and bases / count < 180:  # under 180 bases a spot is one read of 100 to 150 bases, not a pair
        return int(count // 2)
    return int(count)


def choose(runs, limit=None, replicates=False):
    """One run for each biological sample, ordered for downloading; with `replicates`, every run (libraries of one sample are then
    listed apart, each with a note saying whose it is)."""
    best = {}
    for run in runs:
        key = run.get("biosample") or run.get("sample") or run["run"]
        if replicates:
            best[run["run"]] = {**run, "title": f"{run.get('title', '')} (sample {key})"}
        elif key not in best or sum(run["fastq_bytes"]) > sum(best[key]["fastq_bytes"]):
            best[key] = run
    ordered = sorted(best.values(), key=lambda run: (PRIORITY.get(run.get("hiv_context"), 4), sum(run["fastq_bytes"]), run["run"]))
    return ordered[:limit] if limit else ordered


def text(value):
    return json.dumps(str(value), ensure_ascii=False)


HIV = {"donor": "data/ref_genomes/hiv/hiv1.fa", "annotation": "data/ref_genomes/hiv/hiv1.gff", "manifest": None,
       "about": "with HIV-1 present"}


def write(runs, path, name, donor=HIV):
    lines = [f"# Public human whole-genome sequencing runs {donor['about']}, in the order they are downloaded.",
             f"# Made by tools/make_dataset.py from runs that were checked against the archive's records (a HEAD request for each file, nothing downloaded).",
             f"# Reads are paired Illumina; sizes are the gzipped FASTQ bytes of both files. Run `wallaby plan {path} --verify` to see the schedule.",
             f"name = {text(name)}",
             f'donor = {text(donor["donor"])}',
             *([f'donor_annotation = {text(donor["annotation"])}'] if donor.get("annotation") else []),
             *([f'donor_manifest = {text(donor["manifest"])}'] if donor.get("manifest") else ["donor_circular = false"]),
             'recipient = "data/ref_genomes/human/hg38.fa.gz"',
             'recipient_annotation = "data/annotation/gencode.v50.basic.annotation.gtf.gz"',
             'library = "dna"',
             ""]
    for run in runs:
        note = "; ".join(each for each in (run.get("title"), run.get("cell_or_tissue"), run.get("hiv_context", "").replace("_", " ")) if each)
        lines += ["[[runs]]", f"accession = {text(run['run'])}", f"study = {text(run.get('study', ''))}",
                  f"bytes = {sum(run['fastq_bytes'])}", f"pairs = {pairs_of(run)}", f"note = {text(note)}", ""]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="make_dataset")
    parser.add_argument("verified", help="JSON file with the verified runs")
    parser.add_argument("out", help="TOML file to write")
    parser.add_argument("--name", default="hiv1_public_wgs")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--replicates", action="store_true", help="keep every run of a sample, not only its largest")
    parser.add_argument("--donor", help="FASTA of the donor (default HIV-1); with --manifest, a library of many sequences")
    parser.add_argument("--annotation", help="GFF of the donor's genes")
    parser.add_argument("--manifest", help="JSON list of the donor's sequences, as tools/make_donor_library.py writes it")
    arguments = parser.parse_args(argv)
    runs = json.loads(Path(arguments.verified).read_text(encoding="utf-8"))["usable"]
    chosen = choose(runs, arguments.limit, arguments.replicates)
    donor = HIV if not arguments.donor else {"donor": arguments.donor, "annotation": arguments.annotation, "manifest": arguments.manifest,
                                             "about": "to be screened against a library of donors"}
    write(chosen, arguments.out, arguments.name, donor)
    gigabytes = sum(sum(run["fastq_bytes"]) for run in chosen) / 1e9
    print(f"{len(chosen)} runs of {len(runs)} verified, {gigabytes:,.0f} GB, written to {arguments.out}")


if __name__ == "__main__":
    main()
