"""Joins many donors (viruses, transposons) into one donor library, so that a run looks for all of them in the same pass.

    python tools/make_donor_library.py data/ref_genomes/screen [--viruses data/ref_genomes/viruses] [--transposons data/ref_genomes/transposons]
                                       [--extra data/ref_genomes/hiv/hiv1.fa:HIV-1:virus:linear ...]

writes OUT/donors.fa (every sequence once, named by its accession or element id), OUT/donors.gff (the genes of the viruses, as their own
files give them) and OUT/donors.json, the manifest that a dataset names with `donor_manifest`: [{name, label, kind, circular, length}].
A virus folder holds manifest.json ([{label, accession, circular, fasta, gff}]) as the reference fetcher writes it; a transposon folder
holds nonhuman_tes.fa and manifest.json ([{id, name, class, ...}]). Extra single-sequence genomes can be added as FASTA:LABEL:KIND:circular|linear,
with a GFF of the same name beside the FASTA, if there is one.

What the human genome has too is taken out before the library is written (--human, by default the analysis set without its Epstein-Barr contig; --no-mask
to build without): every 25-mer of a donor that occurs in the human genome, on either strand, becomes N, and a donor of which more than 2% of the k-mers are
in the genome is left out. Without it, every human sample seems to hold HPV16 and HPV18 (one simple repeat each), HHV-6 (its telomere repeats) and the
mouse and rat elements that resemble human ones. Stretches that the genome has with a few differences, which no exact k-mer finds, are masked after an alignment of every window of the genome to the
library (35 bases or more, at most 10% wrong). The library written is then read against the genome once more, and the build fails if a single window is shared.
What was done to each donor is in OUT/donors.human.tsv and donors.human.intervals.tsv, and said in the donor's facts on the library page.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
import mask_library  # noqa: E402

HUMAN = "data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz"  # not the analysis set itself: it carries chrEBV, so all of EBV would count as human


def records(path):
    """[(name, label, sequence)] of a FASTA file: the name is the first word of the header, the label the rest."""
    found, name, label, parts = [], None, "", []
    for line in Path(path).read_text(encoding="utf-8-sig").splitlines():
        if line.startswith(">"):
            if name:
                found.append((name, label, "".join(parts)))
            name, _, label = line[1:].strip().partition(" ")
            parts = []
        elif name:
            parts.append(line.strip())
    if name:
        found.append((name, label, "".join(parts)))
    return found


def gff_lines(path):
    """The feature lines of a GFF3 file, without its header lines."""
    return [line for line in Path(path).read_text(encoding="utf-8-sig").splitlines() if line.strip() and not line.startswith("#")]


def of_viruses(folder):
    """Entries of a folder of virus genomes with a manifest: (name, label, kind, circular, sequence, gff lines)."""
    entries = []
    for each in json.loads((folder / "manifest.json").read_text(encoding="utf-8-sig")):
        fasta = ROOT / each["fasta"]
        (name, _, sequence), = records(fasta)
        gff = ROOT / each["gff"] if each.get("gff") else None
        info = {"Virus": each.get("virus"), "Accession": each.get("accession"), "Length": f"{each.get('length', len(sequence)):,} bases",
                "Source": (each.get("source_urls") or [""])[0].split("?")[0], "MD5": each.get("md5")}
        entries.append((name, each.get("label") or name, "virus", bool(each.get("circular")), sequence,
                        gff_lines(gff) if gff and gff.exists() else [], {key: value for key, value in info.items() if value}))
    return entries


NOISE = ("id", "name", "start", "end", "record_length", "md5_library", "ambiguous_bases", "in_library", "length")  # in the manifest, but said better elsewhere on the page


def of_vectors(folder):
    """Entries of the lab-vector / plasmid-backbone decoy folder (kind='vector')."""
    entries = []
    manifest = folder / "manifest.json"
    if manifest.exists():
        loaded = json.loads(manifest.read_text(encoding="utf-8-sig"))
        for each in loaded.get("elements", loaded) if isinstance(loaded, dict) else loaded:
            fasta = ROOT / each["fasta"] if each.get("fasta") else folder / f"{each['name']}.fa"
            if not fasta.exists():
                continue
            (name, _, sequence), = records(fasta)
            info = {"Vector": each.get("name") or name, "Accession": each.get("accession") or name,
                    "Description": each.get("description") or "", "Length": f"{len(sequence):,} bases",
                    "Tool in human cells": "true", "Vector risk": "true"}
            entries.append((name, each.get("name") or name, "vector", bool(each.get("circular", True)), sequence, [],
                            {k: v for k, v in info.items() if v}))
    univec = folder / "UniVec_Core.fa"
    if univec.exists():
        for name, label, sequence in records(univec):
            if len(sequence) < 50:
                continue
            info = {"Vector": label or name, "Accession": name, "Source": "NCBI UniVec_Core",
                    "Length": f"{len(sequence):,} bases", "Tool in human cells": "true", "Vector risk": "true"}
            entries.append((name, label or name, "vector", False, sequence, [], info))
    return entries


def of_transposons(folder, raw=True, exclude_high_risk=False, excluded_out=None):
    """Entries of the transposon library: every element of nonhuman_tes.fa, labelled from the manifest when it has one.

    With `raw` the sequences are those of candidates_unmasked.fa when it is there, so that what the human genome has too is taken out here, in one place, with
    one rule, and said in the facts of each element; nonhuman_tes.fa has had that done already, and says which elements stay.
    With `exclude_high_risk`, elements flagged human_homology_risk == 'high' (the 9 relics with human-lineage relatives) are left out and optionally recorded.
    """
    names, facts, high_risk = {}, {}, set()
    excluded = []
    manifest = folder / "manifest.json"
    if manifest.exists():
        loaded = json.loads(manifest.read_text(encoding="utf-8-sig"))
        loaded = loaded.get("elements", loaded) if isinstance(loaded, dict) else loaded
        for each in loaded:
            if isinstance(each, dict):
                eid = each.get("id")
                names[eid] = each.get("name")
                if exclude_high_risk and str(each.get("human_homology_risk", "")).lower() == "high":
                    high_risk.add(eid)
                    excluded.append({"id": eid, "name": each.get("name"), "class": each.get("class"),
                                     "superfamily": each.get("superfamily"), "reason": "high human_homology_risk (ancient human relic)"})
                facts[eid] = {key.replace("_", " ").capitalize(): str(value) for key, value in each.items()
                              if key not in NOISE and isinstance(value, (str, int, float, bool)) and value != ""}
    if exclude_high_risk and excluded_out is not None:
        Path(excluded_out).parent.mkdir(parents=True, exist_ok=True)
        Path(excluded_out).write_text(json.dumps({"excluded": excluded}, indent=1) + "\n", encoding="utf-8")
    unmasked = folder / "candidates_unmasked.fa"
    originals = {name: sequence for name, _, sequence in records(unmasked)} if raw and unmasked.exists() else {}
    return [(name, names.get(name) or name, "transposon", False, originals.get(name, sequence), [], facts.get(name, {}))
            for name, _, sequence in records(folder / "nonhuman_tes.fa") if name not in high_risk]


def of_extra(spec):
    path, label, kind, shape = (spec.split(":") + ["", "", "linear"])[:4]
    (name, header, sequence), = records(ROOT / path)
    gff = (ROOT / path).with_suffix(".gff")
    return (name, label or name, kind or "virus", shape == "circular", sequence, gff_lines(gff) if gff.exists() else [],
            {"Accession": name, "Description": header, "Length": f"{len(sequence):,} bases"})


def write_fasta(entries, path):
    with open(path, "w", encoding="utf-8") as fasta:
        for name, label, _, _, sequence, _, _ in entries:
            fasta.write(f">{name} {label}\n")
            fasta.writelines(sequence[at:at + 70] + "\n" for at in range(0, len(sequence), 70))


def mask(entries, genomes, folder, k=25, share=0.02, log=print):
    """The donors without what the human genome(s) have too. Returns the new entries and {name: its row of the report}.

    A read from a donor stretch that is also in any human reference (e.g. hg38, T2T-CHM13, HPRC) is human DNA, not donor DNA.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    genome_list = [str(g) for g in (genomes if isinstance(genomes, (list, tuple)) else [genomes])]
    unmasked, masked = folder / "donors.unmasked.fa", folder / "donors.masked.fa"
    write_fasta(entries, unmasked)
    mask_library.main([str(unmasked), *genome_list, "-k", str(k), "--max-shared-share", str(share), "--out", str(masked),
                       "--report", str(folder / "donors.human.tsv"), "--intervals", str(folder / "donors.human.intervals.tsv"),
                       "--summary", str(folder / "donors.human.json"), "-q"])
    with open(folder / "donors.human.tsv", encoding="utf-8") as handle:
        rows = {row["element"]: row for row in csv.DictReader(handle, delimiter="\t")}
    sequences = {name: sequence for name, _, sequence in records(masked)}
    masked.unlink()  # donors.fa is what stays: this one has only the exact k-mers taken out
    kept = []
    for name, label, kind, circular, sequence, gff, info in entries:
        row = rows[name]
        if row["action"] == "removed":
            log(f"  left out: {label or name} ({kind}): {float(row['share']):.1%} of its {k}-mers are in the human genome, {float(row['masked_fraction']):.0%} of it masked")
            continue
        taken = int(row["masked_bp"])
        info = dict(info)
        info["Human genome"] = (f"nothing of it is in the human genome (no {k}-mer in common)" if not taken else
                                f"{taken:,} bases ({taken / len(sequence):.1%}) are also in the human genome, so they are masked (N) and no read can be taken from them")
        kept.append((name, label, kind, circular, sequences[name], gff, info))
    return kept, rows


def with_fact(entry, original, k=25):
    """The entry with its "Human genome" fact written from what was masked: positions that are N now and were not in `original`."""
    name, label, kind, circular, sequence, gff, info = entry
    taken = sum(1 for before, now in zip(original, sequence) if now == "N" and before != "N")
    info = dict(info)
    info["Human genome"] = (f"nothing of it is in the human genome (no {k}-mer in common, and no stretch of 35 bases or more that aligns to it)" if not taken else
                            f"{taken:,} bases ({taken / max(1, len(sequence)):.1%}) are also in the human genome, exactly or with a few differences, so they are masked (N) "
                            "and no read can be taken from them")
    return name, label, kind, circular, sequence, gff, info


def mask_alignments(entries, genome, folder, threads=6, rounds=8, log=print):
    """Masks what the human genome has with a few differences, which no exact k-mer finds: every window of the genome is aligned to the library with bwa
    (tools/check_human.py), and the stretches that align (35 bases or more, at most 10% wrong) become N. Repeats until nothing aligns."""
    import check_human
    folder = Path(folder)
    fasta = folder / "donors.aligncheck.fa"
    for number in range(1, rounds + 2):  # `rounds` times of masking, and a last look that must find nothing
        write_fasta(entries, fasta)
        report = check_human.check(fasta, genome, threads=threads, step=100, log=lambda *_: None)
        spans = report["found_spans"]
        taken = sum(end - start for pieces in spans.values() for start, end in pieces)
        log(f"  alignment check {number}: {report['genome_to_library']['windows']:,} windows of the genome, {report['genome_to_library']['found']:,} align to the library, "
            f"{taken:,} bases to mask ({report['seconds']} s)")
        if not spans:
            fasta.unlink(missing_ok=True)
            return entries
        if number > rounds:
            break
        changed = []
        for each in entries:
            sequence = list(each[4])
            for start, end in spans.get(each[0], []):
                sequence[start:end] = "N" * (end - start)
            changed.append((*each[:4], "".join(sequence), *each[5:]))
        entries = changed
    raise SystemExit(f"still aligned to the human genome after {rounds} rounds of masking: see {fasta}")


def recheck(out, genomes, k=25):
    """Reads the library that was written against the genome(s) once more: not a single k-mer may be shared. Returns the number of shared windows."""
    out = Path(out)
    genome_list = [str(g) for g in (genomes if isinstance(genomes, (list, tuple)) else [genomes])]
    summary = out / "donors.human.recheck.json"
    mask_library.main([str(out / "donors.fa"), *genome_list, "-k", str(k), "--max-shared-share", "1", "--max-masked-fraction", "1",
                       "--out", str(out / "donors.recheck.fa"), "--report", str(out / "donors.recheck.tsv"),
                       "--intervals", str(out / "donors.recheck.intervals.tsv"), "--summary", str(summary), "-q"])
    shared = json.loads(summary.read_text(encoding="utf-8"))["windows_shared"]
    for leftover in ("donors.recheck.fa", "donors.recheck.tsv", "donors.recheck.intervals.tsv"):
        (out / leftover).unlink(missing_ok=True)
    return shared


def build(entries, out):
    seen = set()
    for name, *_ in entries:
        if name in seen:
            raise ValueError(f"the sequence name {name} is used twice")
        seen.add(name)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "donors.fa", "w", encoding="utf-8") as fasta:
        for name, label, kind, circular, sequence, _, _ in entries:
            fasta.write(f">{name} {label}\n")
            fasta.writelines(sequence[at:at + 70] + "\n" for at in range(0, len(sequence), 70))
    with open(out / "donors.gff", "w", encoding="utf-8") as gff:
        gff.write("##gff-version 3\n")
        for _, _, _, _, _, lines, _ in entries:
            gff.writelines(line + "\n" for line in lines)
    manifest = [{"name": name, "label": label, "kind": kind, "circular": circular, "length": len(sequence), "info": info}
                for name, label, kind, circular, sequence, _, info in entries]
    (out / "donors.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(prog="make_donor_library")
    parser.add_argument("out")
    parser.add_argument("--viruses", default="data/ref_genomes/viruses")
    parser.add_argument("--transposons", default="data/ref_genomes/transposons")
    parser.add_argument("--vectors", default="", help="Optional folder of lab-vector / plasmid-backbone decoys (kind=vector)")
    parser.add_argument("--exclude-high-risk", action="store_true", help="Exclude the 9 transposons flagged human_homology_risk=high (ancient human relics)")
    parser.add_argument("--extra", nargs="*", default=["data/ref_genomes/hiv/hiv1.fa:HIV-1:virus:linear"])
    parser.add_argument("--human", nargs="+", default=[HUMAN], help="One or more human reference FASTAs (plain or gzipped) to mask against (e.g. hg38 + T2T-CHM13)")
    parser.add_argument("--no-mask", action="store_true", help="build without taking out what the human genome has (for tests, never for a run)")
    parser.add_argument("-k", type=int, default=25, help="length of the k-mers that count as the same sequence")
    parser.add_argument("--align-check", action=argparse.BooleanOptionalAction, default=True,
                        help="also mask what aligns to the human genome with a few differences (bwa; a few minutes a round)")
    parser.add_argument("--threads", type=int, default=6, help="threads for that alignment")
    arguments = parser.parse_args(argv)
    entries = []
    if (ROOT / arguments.viruses / "manifest.json").exists():
        entries += of_viruses(ROOT / arguments.viruses)
    entries += [of_extra(each) for each in arguments.extra]
    if (ROOT / arguments.transposons / "nonhuman_tes.fa").exists():
        excluded_out = (ROOT / arguments.out / "excluded_human_relics.json") if arguments.exclude_high_risk else None
        entries += of_transposons(ROOT / arguments.transposons, raw=not arguments.no_mask,
                                  exclude_high_risk=arguments.exclude_high_risk, excluded_out=excluded_out)
    else:
        print("no transposon library yet; the donors are the viruses only", file=sys.stderr)
    if arguments.vectors and (ROOT / arguments.vectors).exists():
        entries += of_vectors(ROOT / arguments.vectors)
    genomes = [(ROOT / h).resolve() for h in arguments.human]
    if not arguments.no_mask:
        missing = [str(g) for g in genomes if not g.exists()]
        if missing:
            parser.error(f"human reference(s) missing: {', '.join(missing)}; fetch them, or pass --no-mask")
        before, originals = len(entries), {each[0]: each[4] for each in entries}
        entries, _ = mask(entries, genomes, ROOT / arguments.out, arguments.k)
        print(f"{before - len(entries)} of {before} donors left out, the rest masked where {len(genomes)} human reference(s) have the same {arguments.k}-mers", file=sys.stderr)
        if arguments.align_check:
            for g in genomes:
                entries = mask_alignments(entries, g, ROOT / arguments.out, arguments.threads, log=lambda text: print(text, file=sys.stderr, flush=True))
        entries = [with_fact(each, originals[each[0]], arguments.k) for each in entries]
    manifest = build(entries, ROOT / arguments.out)
    if not arguments.no_mask:
        shared = recheck(ROOT / arguments.out, genomes, arguments.k)
        if shared:
            raise SystemExit(f"{shared:,} windows of the library are still in the human genome after masking")
        print("checked again: not a single window of the library is in the human genome", file=sys.stderr)
    bases = sum(each["length"] for each in manifest)
    kinds = {kind: sum(each["kind"] == kind for each in manifest) for kind in dict.fromkeys(each["kind"] for each in manifest)}
    print(f"{len(manifest)} donor sequences ({', '.join(f'{count} {kind}' for kind, count in kinds.items())}), {bases:,} bases, written to {arguments.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
