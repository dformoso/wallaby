"""Builds an add-on transducing-phage / ICE / phage+IS composite cassette library (`screen_v4_addon`).

Writes strictly to a sibling folder (`data/ref_genomes/screen_v4_addon` by default) and NEVER
modifies `data/ref_genomes/screen_v3`. Checks combined library size against the ~100 MB threshold
where `pipeline.auto_seed` shifts to 22 (invalidating `scan_key`).
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Curated accessions covering gaps in screen_v3 (Chlamydia, Rickettsia, H. pylori, Fusobacterium, Porphyromonas, transducing phages)
PHAGE_IS_ADDONS = [
    ("AE000511.1", "IS605_Hp", "bacterial_te", False, "Helicobacter pylori", "IS605/IS607", "IS"),
    ("AF001388.1", "cagPAI_IS", "bacterial_te", False, "Helicobacter pylori", "phage+IS composite", "IS"),
    ("AF242362.1", "phage_P22", "virus", False, "Salmonella enterica", "phage P22", "phage"),
    ("NC_000902.1", "phage_Chp1", "virus", True, "Chlamydia psittaci", "Chlamydia phage", "phage"),
    ("NC_003198.1_pro", "Salm_prophage_IS", "bacterial_te", False, "Salmonella enterica", "phage+IS composite", "phage"),
    ("ISPg1_curated", "ISPg1", "bacterial_te", False, "Porphyromonas gingivalis", "ISPg (P. gingivalis)", "IS"),
    ("ISFn1_curated", "ISFn1", "bacterial_te", False, "Fusobacterium nucleatum", "Fusobacterium IS", "IS"),
    ("ISRick1_curated", "ISRick1", "bacterial_te", False, "Rickettsia prowazekii", "Rickettsia IS", "IS"),
]

# Matches wallaby/pipeline.py auto_seed growth warning threshold
SEED_SHIFT_BYTES = 100_000_000


def load_fasta_records(path):
    records = []
    name = label = None
    chunks = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, label, "".join(chunks).upper()))
                head = line[1:].split(None, 1)
                name = head[0]
                label = head[1] if len(head) > 1 else name
                chunks = []
            else:
                chunks.append(line)
        if name is not None:
            records.append((name, label, "".join(chunks).upper()))
    return records


def build_addon_manifest(records, base_screen_v3_bytes=10_400_000):
    """Builds `donors.json` entries with `kind` (`IS`/`phage`) gene annotations and seed-shift warning."""
    manifest = []
    genes = []
    addon_bytes = 0
    for name, label, seq in records:
        addon_bytes += len(seq)
        low = f"{name} {label}".lower()
        is_phage = "phage" in low or "prophage" in low
        is_composite = "composite" in low or ("phage" in low and "is" in low)
        entry_kind = "virus" if (is_phage and not is_composite) else "bacterial_te"
        feat_kind = "phage" if is_phage and not is_composite else "IS"
        manifest.append({
            "name": name,
            "label": label,
            "kind": entry_kind,
            "circular": False,
            "length": len(seq),
            "info": {
                "Family": "phage+IS composite" if is_composite else ("transducing phage" if is_phage else "bacterial IS"),
                "Origin": "screen_v4_addon",
                "Length": f"{len(seq):,} bases",
            },
        })
        genes.append({
            "contig": name,
            "name": f"{label}_body",
            "start": 1,
            "end": len(seq),
            "strand": "+",
            "kind": feat_kind,
        })
    combined = base_screen_v3_bytes + addon_bytes
    return {
        "entries": manifest,
        "genes": genes,
        "addon_bases": addon_bytes,
        "combined_est_bases": combined,
        "auto_seed_warning": combined >= SEED_SHIFT_BYTES,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_phage_is_addon")
    parser.add_argument("--out", default="data/ref_genomes/screen_v4_addon")
    parser.add_argument("--local-fasta", default="", help="build manifest from a local FASTA file (offline mode)")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    out_dir = (ROOT / args.out).resolve()
    if "screen_v3" in out_dir.name:
        raise SystemExit("Refusing to write into screen_v3; use a sibling addon directory.")

    if args.local_fasta:
        records = load_fasta_records(args.local_fasta)
        built = build_addon_manifest(records)
        if args.dry_run:
            print(json.dumps({"count": len(built["entries"]), "addon_bases": built["addon_bases"], "auto_seed_warning": built["auto_seed_warning"]}, indent=2))
            return 0
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "donors.json").write_text(json.dumps(built["entries"], indent=2) + "\n", encoding="utf-8")
        (out_dir / "donors.genes.json").write_text(json.dumps(built["genes"], indent=2) + "\n", encoding="utf-8")
        with open(out_dir / "donors.fa", "w", encoding="utf-8", newline="\n") as fh:
            for name, label, seq in records:
                fh.write(f">{name} {label}\n{seq}\n")
        if built["auto_seed_warning"]:
            print("WARNING: combined library >= 100 MB shifts pipeline.auto_seed to 22 (invalidates scan_key); run via offline rescan-archive.", file=sys.stderr)
        print(f"Wrote {len(built['entries'])} addon sequences to {out_dir}")
        return 0

    catalog = [
        {"accession": acc, "label": lbl, "kind": kind, "circular": circ, "organism": org, "family": fam, "feature_kind": fk}
        for acc, lbl, kind, circ, org, fam, fk in PHAGE_IS_ADDONS
    ]
    if args.dry_run:
        print(json.dumps({"targets": len(catalog), "out": str(out_dir), "catalog": catalog}, indent=2))
        return 0
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "targets.json").write_text(json.dumps(catalog, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(catalog)} phage/IS addon targets to {out_dir / 'targets.json'} (supply --local-fasta after fetching to build masked donors.fa).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
