"""Builds an add-on transducing-phage / ICE / pathogenicity-island / intracellular-plasmid library (`screen_v4_addon`).

Writes strictly to a sibling folder (`data/ref_genomes/screen_v4_addon` by default) and NEVER
modifies `data/ref_genomes/screen_v3`. Checks combined library size against the ~100 MB threshold
where `pipeline.auto_seed` shifts to 22 (invalidating `scan_key`).
"""
import argparse
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
DEFAULT_HUMANS = [
    "data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz",
    "data/ref_genomes/human/hs1.fa.gz",
]

# 33 NCBI-verified accessions (20 transducing/prophages + 13 ICEs, pathogenicity islands & intracellular plasmids)
# (accession, label, kind, circular, organism, family, feature_kind)
PHAGE_IS_ADDONS = [
    # 20 transducing phages & prophages
    ("NC_002371.2", "phage_P22", "virus", False, "Salmonella enterica", "phage P22", "phage"),
    ("NC_001895.1", "phage_P2", "virus", False, "Escherichia coli", "phage P2", "phage"),
    ("NC_001609.1", "phage_P4", "virus", False, "Escherichia coli", "phage P4 satellite", "phage"),
    ("NC_000924.1", "phage_933W", "virus", False, "Escherichia coli", "Stx2 prophage 933W", "phage"),
    ("NC_000866.4", "phage_T4", "virus", False, "Escherichia coli", "phage T4", "phage"),
    ("NC_001604.1", "phage_T7", "virus", False, "Escherichia coli", "phage T7", "phage"),
    ("NC_001741.1", "phage_Chp1", "virus", True, "Chlamydia psittaci", "Chlamydia phage Chp1", "phage"),
    ("NC_002194.1", "phage_Chp2", "virus", True, "Chlamydia abortus", "Chlamydia phage Chp2", "phage"),
    ("NC_019928.1", "phage_KHP30", "virus", False, "Helicobacter pylori", "H. pylori phage KHP30", "phage"),
    ("NC_019512.1", "phage_1961P", "virus", False, "Helicobacter pylori", "H. pylori phage 1961P", "phage"),
    ("NC_009526.1", "phage_80alpha", "virus", False, "Staphylococcus aureus", "transducing phage 80alpha", "phage"),
    ("NC_004615.1", "phage_phi11", "virus", False, "Staphylococcus aureus", "transducing phage phi11", "phage"),
    ("NC_005178.1", "phage_D3112", "virus", False, "Pseudomonas aeruginosa", "transposable phage D3112", "phage"),
    ("NC_006548.1", "phage_B3", "virus", False, "Pseudomonas aeruginosa", "transposable phage B3", "phage"),
    ("NC_011222.1", "phage_B40-8", "virus", False, "Bacteroides fragilis", "Bacteroides phage B40-8", "phage"),
    ("NC_049977.1", "phage_crAss001", "virus", False, "Bacteroides intestinalis", "crAss001 gut phage", "phage"),
    ("NC_001335.1", "phage_L5", "virus", False, "Mycobacterium smegmatis", "mycobacteriophage L5", "phage"),
    ("NC_001900.1", "phage_D29", "virus", False, "Mycobacterium tuberculosis", "mycobacteriophage D29", "phage"),
    ("NC_001825.1", "phage_Cp-1", "virus", False, "Streptococcus pneumoniae", "Streptococcus phage Cp-1", "phage"),
    ("NC_013696.1", "phage_phiEf11", "virus", False, "Enterococcus faecalis", "Enterococcus phage phiEf11", "phage"),
    # 13 ICEs, pathogenicity islands & intracellular pathogen plasmids
    ("AF282853.1", "Hp_cagPAI", "bacterial_te", False, "Helicobacter pylori", "H. pylori cagPAI", "IS"),
    ("EU807988.1", "Hp_tfs3_zone", "bacterial_te", False, "Helicobacter pylori", "H. pylori tfs3/plasticity zone", "IS"),
    ("AF261825.2", "Salm_SGI1", "bacterial_te", False, "Salmonella enterica", "Salmonella genomic island 1", "IS"),
    ("AY055428.1", "Vibrio_SXT_ICE", "bacterial_te", False, "Vibrio cholerae", "SXT ICE", "IS"),
    ("AY273869.1", "Pseudo_PAPI1", "bacterial_te", False, "Pseudomonas aeruginosa", "PAPI-1 pathogenicity island", "IS"),
    ("U93688.2", "Staph_SaPI1", "bacterial_te", False, "Staphylococcus aureus", "SaPI1/Tn557 pathogenicity island", "IS"),
    ("AY515263.1", "Bact_CTn341", "bacterial_te", False, "Bacteroides fragilis", "CTn341 conjugative transposon", "IS"),
    ("EU351020.1", "Strep_ICESde3396", "bacterial_te", False, "Streptococcus dysgalactiae", "ICESde3396", "IS"),
    ("AB298504.1", "Kleb_ICEKp1", "bacterial_te", False, "Klebsiella pneumoniae", "ICEKp1", "IS"),
    ("NC_001372.1", "Chlam_pCHL1", "bacterial_te", True, "Chlamydia trachomatis", "Chlamydia cryptic plasmid pCHL1", "IS"),
    ("AF159249.1", "Fuso_pFN1", "bacterial_te", True, "Fusobacterium nucleatum", "Fusobacterium plasmid pFN1", "IS"),
    ("NC_007110.1", "Rick_pRF", "bacterial_te", True, "Rickettsia felis", "Rickettsia conjugative plasmid pRF", "IS"),
    ("NC_004704.2", "Cox_pQpH1", "bacterial_te", True, "Coxiella burnetii", "Coxiella plasmid pQpH1", "IS"),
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
                    records.append((name, label, "".join(chunks).upper().replace("U", "T")))
                head = line[1:].split(None, 1)
                name = head[0]
                label = head[1] if len(head) > 1 else name
                chunks = []
            else:
                chunks.append(line)
        if name is not None:
            records.append((name, label, "".join(chunks).upper().replace("U", "T")))
    return records


def _fetch_one(acc, cache_dir, retries=4):
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / f"{acc}.fa"
    if dest.exists() and dest.stat().st_size > 0:
        recs = load_fasta_records(dest)
        if recs:
            return recs[0][2]
    url = EFETCH_URL.format(acc=acc)
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                text = resp.read().decode("utf-8", "replace")
            if not text.lstrip().startswith(">"):
                raise RuntimeError(f"Non-FASTA response for {acc}: {text[:120]!r}")
            dest.write_text(text, encoding="utf-8", newline="\n")
            time.sleep(0.35)
            recs = load_fasta_records(dest)
            if not recs:
                raise RuntimeError(f"Empty FASTA for {acc}")
            return recs[0][2]
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching {acc}: {last_err}")


def _apply_mask(seq, starts, hit_mask, k):
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import mask_library as ml

    length = len(seq)
    began = starts[hit_mask]
    if began.size == 0:
        return seq, 0
    change = np.bincount(began, minlength=length + 1)[:length + 1] - np.bincount(began + k, minlength=length + 1)[:length + 1]
    covered = np.cumsum(change)[:length] > 0
    masked = int(covered.sum())
    if masked == 0:
        return seq, 0
    arr = bytearray(seq.encode("ascii"))
    for s, e in ml.intervals_of(covered):
        arr[s:e] = b"N" * (e - s)
    return arr.decode("ascii"), masked


def build_addon_manifest(records, base_screen_v3_bytes=10_400_000):
    """Builds `donors.json` entries with `kind` (`IS`/`phage`) gene annotations and seed-shift warning."""
    manifest = []
    genes = []
    addon_bytes = 0
    for name, label, seq in records:
        addon_bytes += len(seq)
        low = f"{name} {label}".lower()
        is_phage = "phage" in low or "prophage" in low
        is_composite = "composite" in low or ("phage" in low and bool(re.search(r"(?:^|[^a-z0-9])is(?:\d|[^a-z0-9]|$)", low)))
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


def _fetch_and_mask(out_dir, humans, k=25, dust=2.0, skip_mask=False, base_screen_v3_bytes=10_400_000):
    cache_dir = out_dir / "sources" / "ncbi"
    raw_entries = []
    for acc, lbl, kind, circ, org, fam, fk in PHAGE_IS_ADDONS:
        print(f"  [{len(raw_entries) + 1}/{len(PHAGE_IS_ADDONS)}] {acc} ({lbl}) ...", file=sys.stderr, flush=True)
        seq = _fetch_one(acc, cache_dir)
        raw_entries.append((acc, lbl, kind, circ, org, fam, fk, seq))

    out_dir.mkdir(parents=True, exist_ok=True)
    unmasked_fa = out_dir / "donors.unmasked.fa"
    with open(unmasked_fa, "w", encoding="utf-8", newline="\n") as fh:
        for acc, lbl, _k, _c, _o, _f, _fk, seq in raw_entries:
            fh.write(f">{acc} {lbl}\n{seq}\n")

    masked_counts = {}
    if skip_mask:
        final_seqs = [e[7] for e in raw_entries]
        masked_counts = {e[0]: 0 for e in raw_entries}
    else:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import mask_library as ml
        genomes = [(ROOT / h).resolve() for h in humans]
        for g in genomes:
            if not g.exists():
                raise SystemExit(f"Missing human reference: {g}")
        lib_records = [(e[0], e[7].encode("ascii")) for e in raw_entries]
        lib = ml.Library(lib_records, k, dust)
        print(f"Masking {len(raw_entries)} sequences ({lib.kmers.size:,} distinct {k}-mers) against {len(genomes)} human reference(s) ...", file=sys.stderr, flush=True)
        t0 = time.monotonic()
        copies, _first_at, _bases = ml.scan_genomes(lib, genomes, chunk_bases=1_000_000)
        print(f"  human scan finished in {time.monotonic() - t0:.1f} s", file=sys.stderr, flush=True)
        final_seqs = []
        for entry, starts, ids in zip(raw_entries, lib.starts, lib.ids):
            hit = copies[ids] > 0
            mseq, mbp = _apply_mask(entry[7], starts, hit, k)
            final_seqs.append(mseq)
            masked_counts[entry[0]] = mbp

    manifest = []
    genes = []
    total_bases = 0
    total_masked = 0
    with open(out_dir / "donors.fa", "w", encoding="utf-8", newline="\n") as fh:
        for (acc, lbl, kind, circ, org, fam, fk, _raw), mseq in zip(raw_entries, final_seqs):
            fh.write(f">{acc} {lbl}\n{mseq}\n")
            mbp = masked_counts[acc]
            total_bases += len(mseq)
            total_masked += mbp
            manifest.append({
                "name": acc,
                "label": lbl,
                "kind": kind,
                "circular": circ,
                "length": len(mseq),
                "info": {
                    "Organism": org,
                    "Family": fam,
                    "Accession": acc,
                    "Origin": "screen_v4_addon",
                    "Length": f"{len(mseq):,} bases",
                    "Human genome": f"{mbp:,} bases masked (N) against hg38+T2T ({k}-mer)" if not skip_mask else "unmasked",
                },
            })
            genes.append({
                "contig": acc,
                "name": f"{lbl}_body",
                "start": 1,
                "end": len(mseq),
                "strand": "+",
                "kind": fk,
            })

    combined = base_screen_v3_bytes + total_bases
    summary = {
        "sequences": len(manifest),
        "phages": sum(1 for m in manifest if m["kind"] == "virus"),
        "bacterial_elements": sum(1 for m in manifest if m["kind"] == "bacterial_te"),
        "addon_bases": total_bases,
        "masked_bases": total_masked,
        "combined_est_bases": combined,
        "auto_seed_warning": combined >= SEED_SHIFT_BYTES,
        "k": k,
        "masked_against": [] if skip_mask else list(humans),
    }
    (out_dir / "donors.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    (out_dir / "donors.genes.json").write_text(json.dumps(genes, indent=2) + "\n", encoding="utf-8")
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if summary["auto_seed_warning"]:
        print("WARNING: combined library >= 100 MB shifts pipeline.auto_seed to 22 (invalidates scan_key); run via offline rescan-archive.", file=sys.stderr)
    print(f"Wrote {len(manifest)} masked addon sequences ({total_bases:,} bp, {total_masked:,} N-masked) to {out_dir}")
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_phage_is_addon")
    parser.add_argument("--out", default="data/ref_genomes/screen_v4_addon")
    parser.add_argument("--local-fasta", default="", help="build manifest from a local FASTA file (offline mode)")
    parser.add_argument("--fetch", action="store_true", help="download all 33 NCBI-verified accessions and mask against human")
    parser.add_argument("--human", nargs="+", default=DEFAULT_HUMANS)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--dust", type=float, default=2.0)
    parser.add_argument("--skip-mask", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    out_dir = (ROOT / args.out).resolve()
    if "screen_v3" in out_dir.name:
        raise SystemExit("Refusing to write into screen_v3; use a sibling addon directory.")

    if args.fetch:
        _fetch_and_mask(out_dir, args.human, k=args.k, dust=args.dust, skip_mask=args.skip_mask)
        return 0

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
    print(f"Wrote {len(catalog)} phage/IS addon targets to {out_dir / 'targets.json'} (pass --fetch to download & mask against human).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
