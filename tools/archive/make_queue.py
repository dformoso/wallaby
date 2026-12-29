"""Builds queue files (datasets/queue/q*.toml) for tools/keep-going.ps1 from the verified list of the earlier search (outputs/overnight/other_virus_wgs_verified.json)
and from the HIV-1 dataset. One run for each biological sample (the largest under 60 GB), runs that are in a dataset file already left out, 25 runs a file.

    python3.14 tools/make_queue.py            # writes the files
    python3.14 tools/make_queue.py --dry      # only says what it would write

The helpers at the top are used by tools/find_wgs.py too."""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
QUEUE = ROOT / "datasets" / "queue"
BATCH = 25
LIMIT = 60e9


def used_accessions(*, only=None):
    """Every accession named in a dataset file or in the queue (done or not). `only`: file names to read instead of all."""
    files = [ROOT / "datasets" / name for name in only] if only else list((ROOT / "datasets").glob("*.toml")) + list(QUEUE.glob("**/*.toml"))
    found = set()
    for file in files:
        if file.exists():
            found |= set(re.findall(r'accession = "(\w+)"', file.read_text(encoding="utf-8")))
    return found


def header_text():
    """The settings every queue file shares: the donor library, the recipient, the titles (copied from datasets/virus_wgs.toml)."""
    text = (ROOT / "datasets" / "virus_wgs.toml").read_text(encoding="utf-8")
    return text[text.index('donor = "'):text.index("[[runs]]")].strip()


def toml_text(name, runs):
    lines = ["# Made by tools/make_queue.py or tools/find_wgs.py; run by tools/keep-going.ps1.", f'name = "{name}"', header_text(), ""]
    for run in runs:
        note = re.sub(r'["\\\r\n\t]+', " ", run["note"])[:230]
        lines += ["[[runs]]", f'accession = "{run["accession"]}"', f'study = "{run["study"]}"']
        if run.get("bytes"):
            lines.append(f'bytes = {int(run["bytes"])}')
        lines += [f'note = "{note}"', ""]
    return "\n".join(lines)


def next_number(out=QUEUE):
    numbers = [int(m[1]) for f in Path(out).glob("**/q*.toml") if (m := re.match(r"q(\d+)", f.name))]
    return max(numbers, default=0) + 1


def write_batches(runs, *, dry=False, out=QUEUE):
    """Writes the runs, 25 to a file, as the next q<number>.toml files. Returns the names written."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "done").mkdir(exist_ok=True)
    names, number = [], next_number(out)
    for start in range(0, len(runs), BATCH):
        chunk = runs[start:start + BATCH]
        name = f"queue_{number:03d}"
        if not dry:
            (out / f"q{number:03d}.toml").write_text(toml_text(name, chunk), encoding="utf-8", newline="\n")
        print(f"{name}: {len(chunk)} runs, {sum(r.get('bytes') or 0 for r in chunk) / 1e9:,.0f} GB of FASTQ" + (" (dry run)" if dry else ""))
        names.append(name)
        number += 1
    return names


def fastq_size(value):
    if isinstance(value, (list, tuple)):
        return sum(int(x) for x in value)
    return sum(int(x) for x in re.findall(r"\d+", str(value or "")))


def main(dry):
    done = used_accessions()
    data = json.loads((ROOT / "outputs" / "overnight" / "other_virus_wgs_verified.json").read_text(encoding="utf-8"))
    best = {}
    for run in data["usable"]:
        size = fastq_size(run.get("fastq_bytes"))
        if run["run"] in done or run.get("usable_for_wallaby") is False or not 0 < size <= LIMIT:
            continue
        key = run.get("biosample") or run.get("sample") or run["run"]
        if key not in best or size > best[key][0]:
            best[key] = (size, run)

    def order(item):
        size, run = item
        known = str(run.get("integration_known", ""))
        return (0 if "known" in known else 1 if "expected" in known else 2, size)

    runs = [{"accession": r["run"], "study": r["study"], "bytes": s,
             "note": f'{r.get("virus", "?")}: {r.get("cell_or_tissue", "")} | {r.get("title", "")[:110]} | {s / 1e9:.1f} GB [{r.get("integration_known", "")}]'}
            for s, r in sorted(best.values(), key=order)]
    print(f"{len(runs)} samples from the verified list are not yet in a dataset or the queue")
    hiv = []
    if not any(QUEUE.glob("**/q000*.toml")):
        already = used_accessions(only=["overnight_screen.toml", "virus_wgs.toml"])
        for m in re.finditer(r'accession = "(\w+)"\s*\nstudy = "(\w+)"', (ROOT / "datasets" / "hiv1_public_wgs.toml").read_text(encoding="utf-8")):
            if m[1] not in already:
                hiv.append({"accession": m[1], "study": m[2], "note": f"HIV-1 public WGS (datasets/hiv1_public_wgs.toml) | {m[2]}"})
        if hiv and not dry:
            QUEUE.mkdir(parents=True, exist_ok=True)
            (QUEUE / "q000_hiv1.toml").write_text(toml_text("queue_000_hiv1", hiv), encoding="utf-8", newline="\n")
        print(f"queue_000_hiv1: {len(hiv)} HIV-1 runs" + (" (dry run)" if dry else ""))
    write_batches(runs, dry=dry)


if __name__ == "__main__":
    main("--dry" in sys.argv)
