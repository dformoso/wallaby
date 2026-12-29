"""Builds data/ref_genomes/screen_v3: focused in-human bacteria + viruses + shared-TEs + vector decoys + negative controls.

Delineates 5 explicit donor `kind` categories:
  * virus        -- human integrating viruses (incl. HIV-1 HXB2, high-risk HPVs, BK/JC, B19V) + human-gut/transposable phages (Mu, P1, lambda, crAssphage)
  * bacterial_te -- prokaryotic IS/Tn/ICE elements with 0 shared non-low-complexity 25-mers against hg38 + T2T-CHM13v2 (masked to 0 shared 25-mers)
  * shared_te    -- bacterial TEs that share non-low-complexity 25-mers with human OR belong to human-shared superfamilies (IS630/Tc1-mariner, Group II introns);
                    kept (not dropped) with only low-complexity / high-copy (>=50x) human 25-mers masked so RepeatMasker non-reference filtering can score them
  * vector       -- lab vectors / plasmids / UniVec_Core kit-contamination decoys
  * control      -- 3 non-human eukaryotic negative controls (Ac, P element, Cer1)

Run inside the engine container (has numpy) or with host python3.14 if numpy is installed:
    docker run --rm -v "c:/Users/gaming/programming/wallaby:/wallaby" -w /wallaby --entrypoint python3 dformoso/wallaby-engine:2026.12 tools/build_screen_v3.py
"""
import argparse
import csv
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import make_donor_library as mdl  # noqa: E402
import mask_library as ml  # noqa: E402

ISFINDER_URL = "https://raw.githubusercontent.com/thanhleviet/ISfinder-sequences/master/IS.fna"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"

EXTRA_VIRUSES = [
    ("J04353.1", "hpv31", True, False, "Human papillomavirus 31 (HPV31)"),
    ("M12732.1", "hpv33", True, False, "Human papillomavirus 33 (HPV33)"),
    ("X74479.1", "hpv45", True, False, "Human papillomavirus 45 (HPV45)"),
    ("X74481.1", "hpv52", True, False, "Human papillomavirus 52 (HPV52)"),
    ("D90400.1", "hpv58", True, False, "Human papillomavirus 58 (HPV58)"),
    ("NC_001538.1", "bkpyv", True, False, "BK polyomavirus (BKPyV)"),
    ("NC_001699.1", "jcpyv", True, False, "JC polyomavirus (JCPyV)"),
    ("NC_000883.2", "b19v", False, False, "Human parvovirus B19 (B19V)"),
    ("NC_000929.1", "phage_mu", False, True, "Enterobacteria phage Mu (transposable phage)"),
    ("NC_005856.1", "phage_p1", False, True, "Enterobacteria phage P1"),
    ("NC_001416.1", "phage_lambda", False, True, "Enterobacteria phage lambda"),
    ("NC_024711.1", "crassphage", True, True, "Carjivirus communis (crAssphage)"),
]

MICROBIOME_TES = [
    ("AJ311171.1", "CTnDOT", "Bacteroides thetaiotaomicron", "CTnDOT (conjugative transposon)", False),
    ("U09422.1", "Tn916", "Enterococcus faecalis", "Tn916 (conjugative transposon)", False),
    ("M97297.1", "Tn1546", "Enterococcus faecium", "Tn3-family (Tn1546)", False),
    ("AF333235.1", "Tn5397", "Clostridioides difficile", "Tn5397 (conjugative transposon)", False),
    ("Y13600.1", "Tn551", "Staphylococcus aureus", "Tn3-family (Tn551)", False),
    ("X03216.1", "Tn554", "Staphylococcus aureus", "Tn554 (site-specific transposon)", False),
    ("EU176011.1", "Tn4401", "Klebsiella pneumoniae", "Tn3-family (Tn4401)", False),
    ("AF071413.3", "Tn21", "Escherichia coli / Shigella", "Tn3-family (Tn21)", False),
    ("Z00027.1", "Tn501", "Pseudomonas aeruginosa", "Tn3-family (Tn501)", False),
    ("X17348.1", "IS6110", "Mycobacterium tuberculosis", "IS3 (IS6110)", False),
    ("M17124.1", "Tn4351", "Bacteroides fragilis", "IS4351 composite Tn (Tn4351)", False),
    ("U50902.1", "Ll.LtrB", "Lactococcus lactis", "Group II intron", True),
    ("Y11597.1", "RmInt1", "Sinorhizobium meliloti", "Group II intron", True),
]

BACT_ORGS = (
    "Escherichia", "Salmonella", "Proteus", "Shigella", "Bacillus", "Staphylococcus",
    "Enterococcus", "Klebsiella", "Pseudomonas", "Streptococcus", "Bacteroides",
    "Clostridium", "Clostridioides", "Helicobacter", "Mycobacterium", "Neisseria",
)
CONTROL_IDS = ("Ac", "P_Dmel", "Cer1")
SHARED_SUPERFAMILY_RE = re.compile(r"\bis630\b|group ii intron", re.IGNORECASE)
DEFAULT_HUMANS = [
    "data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz",
    "data/ref_genomes/human/hs1.fa.gz",
]


def _download_text(url, dest, timeout=120):
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest.read_text(encoding="utf-8", errors="replace")
    req = urllib.request.Request(url, headers={"User-Agent": "wallaby/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    dest.write_text(text, encoding="utf-8")
    return text


def _fetch_ncbi_batch(accs, cache_dir):
    """Downloads missing NCBI accessions one by one (cached) and returns {acc: (header, seq)}."""
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    missing = [acc for acc in accs if not (cache_dir / f"{acc}.fa").exists() or (cache_dir / f"{acc}.fa").stat().st_size == 0]
    for acc in missing:
        url = EFETCH_URL.format(acc=acc)
        print(f"  fetching NCBI {acc} ...", file=sys.stderr, flush=True)
        text = _download_text(url, cache_dir / f"{acc}.fa", timeout=90)
        if not text.lstrip().startswith(">"):
            (cache_dir / f"{acc}.fa").unlink(missing_ok=True)
            raise RuntimeError(f"Unexpected NCBI response for {acc}: {text[:120]!r}")
        time.sleep(0.35)
    for acc in accs:
        recs = mdl.records(cache_dir / f"{acc}.fa")
        if not recs:
            raise RuntimeError(f"No FASTA record in {cache_dir / f'{acc}.fa'}")
        name, label, seq = recs[0]
        out[acc] = (f"{name} {label}".strip(), seq.upper().replace("U", "T"))
    return out


def _sanitize_id(text):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text).strip("_")


def assemble_candidates(sources_dir):
    """Returns list of candidate tuples: (name, label, kind, circular, seq, gff_lines, info)."""
    entries = []
    used_ids = set()

    def add(name, label, kind, circular, seq, gff, info):
        clean_seq = re.sub(r"\s+", "", seq).upper().replace("U", "T")
        if not clean_seq or name in used_ids:
            return False
        used_ids.add(name)
        entries.append((name, label, kind, circular, clean_seq, gff, dict(info)))
        return True

    # 1. Existing 12 human viruses + proviral HIV-1 HXB2
    for row in mdl.of_viruses(ROOT / "data/ref_genomes/viruses"):
        add(*row)
    hiv_path = ROOT / "data/ref_genomes/hiv/hiv1_hxb2.fa"
    if hiv_path.exists():
        add(*mdl.of_extra("data/ref_genomes/hiv/hiv1_hxb2.fa:HIV-1:virus:linear"))
    else:
        add(*mdl.of_extra("data/ref_genomes/hiv/hiv1.fa:HIV-1:virus:linear"))

    # 2. Extra human viruses & transposable/gut bacteriophages
    all_accs = [a for a, *_ in EXTRA_VIRUSES] + [a for a, *_ in MICROBIOME_TES]
    ncbi = _fetch_ncbi_batch(all_accs, sources_dir / "ncbi")
    for acc, label, circular, is_phage, title in EXTRA_VIRUSES:
        header, seq = ncbi[acc]
        info = {"Virus": title, "Accession": acc, "Length": f"{len(seq):,} bases", "Source": "NCBI nuccore"}
        if is_phage:
            info["Phage"] = "true"
            info["Origin"] = "Human-associated / transposable bacteriophage"
        add(acc, label, "virus", circular, seq, [], info)

    # 3. 16 curated bacterial transposons from data/ref_genomes/transposons
    te_dir = ROOT / "data/ref_genomes/transposons"
    if (te_dir / "manifest.json").exists():
        loaded = json.loads((te_dir / "manifest.json").read_text(encoding="utf-8-sig"))
        elems = {e["id"]: e for e in (loaded.get("elements", loaded) if isinstance(loaded, dict) else loaded) if isinstance(e, dict)}
        unmasked_recs = {n: s for n, _, s in mdl.records(te_dir / "candidates_unmasked.fa")} if (te_dir / "candidates_unmasked.fa").exists() else {}
        fallback_recs = {n: s for n, _, s in mdl.records(te_dir / "nonhuman_tes.fa")} if (te_dir / "nonhuman_tes.fa").exists() else {}
        for eid, meta in elems.items():
            org = str(meta.get("organism") or "")
            if any(org.startswith(prefix) for prefix in BACT_ORGS):
                seq = unmasked_recs.get(eid) or fallback_recs.get(eid)
                if not seq:
                    continue
                info = {k.replace("_", " ").capitalize(): str(v) for k, v in meta.items()
                        if k not in mdl.NOISE and isinstance(v, (str, int, float, bool)) and v != ""}
                info["Source"] = info.get("Source") or "Curated bacterial TE"
                info["Origin"] = "Bacterial"
                if SHARED_SUPERFAMILY_RE.search(f"{meta.get('superfamily','')} {meta.get('name','')} {eid}"):
                    info["_superfamily_shared"] = "true"
                add(eid, meta.get("name") or eid, "bacterial_te", False, seq, [], info)

    # 4. 13 key human-microbiome / clinical conjugative TEs & bacterial Group II introns
    for acc, label, organism, family, is_group2 in MICROBIOME_TES:
        _, seq = ncbi[acc]
        info = {
            "Accession": acc, "Organism": organism, "Family": family,
            "Length": f"{len(seq):,} bases", "Source": "NCBI nuccore", "Origin": "Bacterial",
        }
        if is_group2:
            info["Superfamily"] = "Group II intron (LINE-like RT)"
            info["_superfamily_shared"] = "true"
        add(acc, label, "bacterial_te", False, seq, [], info)

    # 5. Full prokaryotic ISfinder catalog (deduplicated, sanitized IDs, >= 100 bp)
    is_path = sources_dir / "ISfinder.fna"
    print(f"Loading ISfinder from {is_path} ...", file=sys.stderr, flush=True)
    _download_text(ISFINDER_URL, is_path, timeout=180)
    is_best = {}
    for raw_name, raw_rest, seq in mdl.records(is_path):
        header = f"{raw_name} {raw_rest}".strip()
        sid = _sanitize_id(header)
        clean_seq = re.sub(r"\s+", "", seq).upper().replace("U", "T")
        if not sid or len(clean_seq) < 100:
            continue
        prev = is_best.get(sid)
        if prev is None or len(clean_seq) > len(prev[1]):
            is_best[sid] = (header, clean_seq)
    added_is = 0
    for sid, (header, seq) in sorted(is_best.items()):
        if sid in used_ids:
            continue
        parts = header.split("_")
        label = parts[0] or sid
        family = parts[1] if len(parts) > 1 else ""
        group = "_".join(parts[2:]) if len(parts) > 2 else ""
        info = {"Family": family, "Group": group, "Source": "ISfinder", "Origin": "Bacterial"}
        if SHARED_SUPERFAMILY_RE.search(f"{family} {group} {label}"):
            info["_superfamily_shared"] = "true"
        if add(sid, label, "bacterial_te", False, seq, [], {k: v for k, v in info.items() if v}):
            added_is += 1
    print(f"  ISfinder unique >=100 bp added: {added_is:,}", file=sys.stderr, flush=True)

    # 6. Lab vectors / plasmid-backbone decoys
    if (ROOT / "data/ref_genomes/vectors").exists():
        for row in mdl.of_vectors(ROOT / "data/ref_genomes/vectors"):
            add(*row)

    # 7. Negative controls (3 non-human eukaryotic TEs)
    if (te_dir / "manifest.json").exists():
        loaded = json.loads((te_dir / "manifest.json").read_text(encoding="utf-8-sig"))
        elems = {e["id"]: e for e in (loaded.get("elements", loaded) if isinstance(loaded, dict) else loaded) if isinstance(e, dict)}
        unmasked_recs = {n: s for n, _, s in mdl.records(te_dir / "candidates_unmasked.fa")} if (te_dir / "candidates_unmasked.fa").exists() else {}
        fallback_recs = {n: s for n, _, s in mdl.records(te_dir / "nonhuman_tes.fa")} if (te_dir / "nonhuman_tes.fa").exists() else {}
        for cid in CONTROL_IDS:
            meta = elems.get(cid)
            if not meta:
                continue
            seq = unmasked_recs.get(cid) or fallback_recs.get(cid)
            if not seq:
                continue
            info = {k.replace("_", " ").capitalize(): str(v) for k, v in meta.items()
                    if k not in mdl.NOISE and isinstance(v, (str, int, float, bool)) and v != ""}
            info["Control role"] = "Negative control (non-human eukaryote; should not appear in human tissue)"
            info["Origin"] = f"Negative control ({meta.get('organism', 'non-human eukaryote')})"
            info["Tool in human cells"] = "false"
            add(f"ctrl_{cid}", meta.get("name") or cid, "control", False, seq, [], info)

    return entries


def _apply_mask(seq, starts, hit_mask, k):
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


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_screen_v3")
    parser.add_argument("--out", default="data/ref_genomes/screen_v3")
    parser.add_argument("--human", nargs="+", default=DEFAULT_HUMANS)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--dust", type=float, default=2.0)
    parser.add_argument("--high-copy", type=int, default=50, help="Mask human 25-mers with >= this many genome copies on shared_te entries")
    args = parser.parse_args(argv)

    out_dir = ROOT / args.out
    sources_dir = out_dir / "sources"
    out_dir.mkdir(parents=True, exist_ok=True)
    genomes = [(ROOT / h).resolve() for h in args.human]
    for g in genomes:
        if not g.exists():
            parser.error(f"Missing human reference: {g}")

    t0 = time.monotonic()
    entries = assemble_candidates(sources_dir)
    print(f"Assembled {len(entries):,} candidates ({sum(len(e[4]) for e in entries):,} bp)", file=sys.stderr, flush=True)
    mdl.write_fasta(entries, out_dir / "donors.unmasked.fa")

    lib_records = [(e[0], e[4].encode("ascii")) for e in entries]
    lib = ml.Library(lib_records, args.k, args.dust)
    print(f"Scanning {len(genomes)} human reference(s) for {lib.kmers.size:,} distinct {args.k}-mers ...", file=sys.stderr, flush=True)
    last_gb = [0]

    def progress(bases):
        if bases - last_gb[0] >= 500_000_000:
            last_gb[0] = bases
            print(f"  {bases / 1e9:.2f} Gbases read ({time.monotonic() - t0:.0f} s)", file=sys.stderr, flush=True)

    copies, first_at, bases_read = ml.scan_genomes(lib, genomes, chunk_bases=1_000_000, progress=progress)

    kept_entries = []
    report_rows = []
    removed = []
    for (name, label, kind, circular, seq, gff, info), starts, ids, counted in zip(entries, lib.starts, lib.ids, lib.counted):
        hit = copies[ids] > 0
        kmers = int(counted.sum())
        shared_kmers = int((hit & counted).sum())
        share = shared_kmers / kmers if kmers else 0.0
        super_shared = info.pop("_superfamily_shared", "") == "true"

        if kind == "bacterial_te":
            if super_shared or shared_kmers >= 1:
                final_kind = "shared_te"
                high_copy_hit = hit & ((~counted) | (copies[ids] >= args.high_copy))
                masked_seq, masked_bp = _apply_mask(seq, starts, high_copy_hit, args.k)
                frac = masked_bp / max(1, len(seq))
                action = "removed" if (share > 0.50 or frac > 0.70) else ("masked" if masked_bp else "kept")
                info["Origin"] = "Bacterial (also found in / homologous to human)"
                parts = []
                if super_shared:
                    parts.append("Shared superfamily with human TEs (IS630/Tc1-mariner or Group II intron/LINE-1 RT)")
                if shared_kmers >= 1:
                    parts.append(f"{shared_kmers:,} non-low-complexity {args.k}-mers shared with hg38/T2T")
                info["Human homology"] = "; ".join(parts) + "; scored outside known human TE sites"
                info["Human genome"] = (
                    f"{masked_bp:,} low-complexity/high-copy (>={args.high_copy}x) bases masked (N); "
                    f"{shared_kmers:,} unique/low-copy shared {args.k}-mers retained for RepeatMasker-filtered calling"
                )
            else:
                final_kind = "bacterial_te"
                masked_seq, masked_bp = _apply_mask(seq, starts, hit, args.k)
                frac = masked_bp / max(1, len(seq))
                action = "removed" if frac > 0.50 else ("masked" if masked_bp else "kept")
                info["Origin"] = "Bacterial-only (not in human genome)"
                info["Human genome"] = (
                    f"nothing of it is in the human genome (no {args.k}-mer in common)" if not masked_bp
                    else f"{masked_bp:,} low-complexity bases ({frac:.1%}) masked (N); 0 non-low-complexity {args.k}-mers shared with hg38/T2T"
                )
        else:
            final_kind = kind
            masked_seq, masked_bp = _apply_mask(seq, starts, hit, args.k)
            frac = masked_bp / max(1, len(seq))
            action = "removed" if (share > 0.02 or frac > 0.50) else ("masked" if masked_bp else "kept")
            info["Human genome"] = (
                f"nothing of it is in the human genome (no {args.k}-mer in common)" if not masked_bp
                else f"{masked_bp:,} bases ({frac:.1%}) masked (N) where hg38/T2T shares {args.k}-mers"
            )

        report_rows.append({
            "element": name, "label": label, "kind": final_kind, "length": len(seq),
            "windows": int(starts.size), "windows_hit": int(hit.sum()), "kmers": kmers,
            "shared_kmers": shared_kmers, "share": f"{share:.4f}", "masked_bp": masked_bp,
            "masked_fraction": f"{frac:.4f}", "action": action,
        })
        if action == "removed":
            removed.append({"name": name, "label": label, "kind": final_kind, "share": round(share, 4), "masked_fraction": round(frac, 4)})
            continue
        kept_entries.append((name, label, final_kind, circular, masked_seq, gff, info))

    # Write report TSV and donors
    with open(out_dir / "donors.human.tsv", "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, fieldnames=["element", "label", "kind", "length", "windows", "windows_hit", "kmers", "shared_kmers", "share", "masked_bp", "masked_fraction", "action"], delimiter="\t")
        w.writeheader()
        w.writerows(report_rows)

    manifest = mdl.build(kept_entries, out_dir)

    # Recheck strict categories (virus, bacterial_te, vector, control) have 0 shared 25-mers with human
    strict_entries = [e for e in kept_entries if e[2] != "shared_te"]
    strict_fa = out_dir / "donors.strict_recheck.fa"
    mdl.write_fasta(strict_entries, strict_fa)
    recheck_summary = out_dir / "donors.human.recheck.json"
    ml.main([str(strict_fa), *[str(g) for g in genomes], "-k", str(args.k),
             "--max-shared-share", "1", "--max-masked-fraction", "1",
             "--out", str(out_dir / "recheck.tmp.fa"), "--report", str(out_dir / "recheck.tmp.tsv"),
             "--intervals", str(out_dir / "recheck.tmp.intervals.tsv"), "--summary", str(recheck_summary), "-q"])
    strict_shared = json.loads(recheck_summary.read_text(encoding="utf-8"))["windows_shared"]
    for leftover in ("donors.strict_recheck.fa", "recheck.tmp.fa", "recheck.tmp.tsv", "recheck.tmp.intervals.tsv"):
        (out_dir / leftover).unlink(missing_ok=True)
    if strict_shared:
        raise SystemExit(f"Strict recheck failed: {strict_shared:,} shared {args.k}-mers remain in non-shared_te donors")

    counts = {}
    for item in manifest:
        counts[item["kind"]] = counts.get(item["kind"], 0) + 1
    summary = {
        "k": args.k, "dust": args.dust, "high_copy_mask": args.high_copy,
        "genomes": [g.name for g in genomes], "genome_bases_read": bases_read,
        "candidates": len(entries), "kept": len(manifest), "removed": len(removed),
        "by_kind": counts, "total_bases": sum(m["length"] for m in manifest),
        "strict_shared_windows": strict_shared,
        "seconds": round(time.monotonic() - t0, 1),
        "removed_examples": removed[:40],
    }
    (out_dir / "donors.human.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(f"screen_v3 complete: {len(manifest):,} sequences ({counts}), {summary['total_bases']:,} bp, strict_shared={strict_shared} in {summary['seconds']:.1f} s", file=sys.stderr, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
