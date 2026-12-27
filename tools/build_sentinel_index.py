"""Builds the real human-masked 12-bucket sentinel marker index (`data/ref_genomes/sentinel/`).

Fetches 41 NCBI-verified RefSeq marker slices covering the 11 organism buckets in `wallaby/sentinel.py`
(`seq_start=1&seq_stop=60000` for bacterial/yeast chromosomes > 60 kb; full sequence for organellar
mtDNA/chloroplast markers <= 160 kb), adds local `data/ref_genomes/vectors/*.fa` for `"vector"`
(capped at 250 kb total), masks shared 25-mers against `hg38` + `hs1` so human reads never trigger
false positives, and writes:
  * `sentinel_index.json` -- `{bucket: [masked_seq, ...]}` for `wallaby sentinel-scan`
  * `sentinel_markers.fa` -- `>SENTINEL_<bucket>|<acc>` FASTA for the MMseqs2 target DB
  * `summary.json`        -- counts and masked bases per bucket
"""
import argparse
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text{slice_q}"
DEFAULT_HUMANS = [
    "data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz",
    "data/ref_genomes/human/hs1.fa.gz",
]

# 41 NCBI-verified RefSeq accessions grouped into exact `wallaby/sentinel.py` buckets
# (accession, organism_label, slice_60kb)
SENTINEL_SPECS = {
    "kitome_reagent": [
        ("NC_004463.1", "Bradyrhizobium diazoefficiens USDA 110", True),
        ("NC_010511.1", "Methylobacterium sp. 4-46", True),
        ("NC_006085.1", "Cutibacterium acnes KPA171202", True),
        ("NC_009085.1", "Acinetobacter baumannii ATCC 17978", True),
        ("NC_002516.2", "Pseudomonas aeruginosa PAO1", True),
        ("NC_010943.1", "Stenotrophomonas maltophilia K279a", True),
        ("NC_007958.1", "Rhodopseudomonas palustris BisB5", True),
    ],
    "intracellular": [
        ("NC_000117.1", "Chlamydia trachomatis D/UW-3/CX", True),
        ("NC_000962.3", "Mycobacterium tuberculosis H37Rv", True),
        ("NC_000963.1", "Rickettsia prowazekii Madrid E", True),
        ("NC_002971.4", "Coxiella burnetii RSA 493", True),
        ("NC_002942.5", "Legionella pneumophila Philadelphia 1", True),
        ("NC_003210.1", "Listeria monocytogenes EGD-e", True),
        ("NC_005956.1", "Bartonella henselae Houston-1", True),
        ("NC_003317.1", "Brucella melitensis 16M chrI", True),
    ],
    "mucosal_gut": [
        ("NC_000915.1", "Helicobacter pylori 26695", True),
        ("NC_003228.3", "Bacteroides fragilis NCTC 9343", True),
        ("NC_004663.1", "Bacteroides thetaiotaomicron VPI-5482", True),
        ("NC_009089.1", "Clostridioides difficile 630", True),
        ("NC_004668.1", "Enterococcus faecalis V583", True),
        ("NC_010655.1", "Akkermansia muciniphila ATCC BAA-835", True),
    ],
    "oral_flora": [
        ("NC_003454.1", "Fusobacterium nucleatum ATCC 25586", True),
        ("NC_002950.2", "Porphyromonas gingivalis W83", True),
        ("NC_004350.2", "Streptococcus mutans UA159", True),
        ("NC_014370.1", "Prevotella melaninogenica ATCC 25845", True),
        ("NC_013520.1", "Veillonella parvula DSM 2008", True),
        ("NC_013715.1", "Rothia mucilaginosa DY-18", True),
        ("NC_000907.1", "Haemophilus influenzae Rd KW20", True),
    ],
    "enterobacterales": [
        ("NC_000913.3", "Escherichia coli K-12 MG1655", True),
        ("NC_003197.2", "Salmonella enterica Typhimurium LT2", True),
        ("NC_016845.1", "Klebsiella pneumoniae HS11286", True),
        ("NC_004337.2", "Shigella flexneri 2a 301", True),
    ],
    "mycoplasma": [
        ("NC_014448.1", "Mesomycoplasma hyorhinis HUB-1", True),
        ("NC_000912.1", "Mycoplasmoides pneumoniae M129", True),
    ],
    "yeast": [
        ("NC_001133.9", "Saccharomyces cerevisiae S288C chrI", True),
        ("NC_001224.1", "Saccharomyces cerevisiae S288C mtDNA", False),
    ],
    "mouse": [
        ("NC_005089.1", "Mus musculus mtDNA", False),
    ],
    "rat": [
        ("NC_001665.2", "Rattus norvegicus mtDNA", False),
    ],
    "insect": [
        ("NC_024511.2", "Drosophila melanogaster mtDNA", False),
    ],
    "plant": [
        ("NC_000932.1", "Arabidopsis thaliana chloroplast", False),
        ("NC_001666.2", "Zea mays chloroplast", False),
    ],
    "commensal_fungi": [
        ("NC_032096.1", "Candida albicans SC5314 mtDNA", False),
        ("NC_009896.1", "Malassezia globosa chr1", True),
        ("NC_007194.1", "Aspergillus fumigatus chr1", True),
        ("NC_026745.1", "Cryptococcus neoformans chr1", True),
    ],
    "gut_parasite": [
        ("NC_030294.1", "Blastocystis sp.", True),
        ("NW_001815064.1", "Trichomonas vaginalis", True),
        ("NC_001836.1", "Entamoeba histolytica rDNA", False),
        ("NC_002545.1", "Schistosoma mansoni mtDNA", False),
    ],
    "intracellular_protozoa": [
        ("NC_001547.1", "Toxoplasma gondii apicoplast", False),
        ("NC_002375.1", "Plasmodium falciparum mtDNA", False),
        ("NC_000894.1", "Trypanosoma brucei kDNA", True),
    ],
    "dietary_animal": [
        ("NC_006853.1", "Bos taurus mtDNA", False),
        ("NC_000845.1", "Sus scrofa mtDNA", False),
        ("NC_001323.1", "Gallus gallus mtDNA", False),
    ],
    "dietary_plant": [
        ("NC_002762.1", "Triticum aestivum chloroplast", False),
        ("NC_001320.1", "Oryza sativa chloroplast", False),
        ("NC_007942.1", "Glycine max chloroplast", False),
    ],
    "arthropod_vector": [
        ("NC_035159.1", "Aedes aegypti mtDNA", False),
        ("NC_002084.1", "Anopheles gambiae mtDNA", False),
        ("NC_002010.1", "Ixodes hexagonus mtDNA", False),
    ],
}


def _parse_fasta(path):
    import gzip
    recs = []
    name = None
    chunks = []
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if str(path).lower().endswith(".gz") else (lambda p: open(p, encoding="utf-8", errors="replace"))
    with opener(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(chunks).upper().replace("U", "T")))
                name = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
        if name is not None:
            recs.append((name, "".join(chunks).upper().replace("U", "T")))
    return recs


def _fetch_marker(acc, slice_60kb, cache_dir, retries=4):
    cache_dir.mkdir(parents=True, exist_ok=True)
    tag = f"{acc}_60k" if slice_60kb else acc
    dest = cache_dir / f"{tag}.fa"
    if dest.exists() and dest.stat().st_size > 0:
        recs = _parse_fasta(dest)
        if recs:
            return recs[0][1]
    slice_q = "&seq_start=1&seq_stop=60000" if slice_60kb else ""
    url = EFETCH_URL.format(acc=acc, slice_q=slice_q)
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
            with urllib.request.urlopen(req, timeout=90) as resp:
                text = resp.read().decode("utf-8", "replace")
            if not text.lstrip().startswith(">"):
                raise RuntimeError(f"Non-FASTA response for {acc}: {text[:120]!r}")
            dest.write_text(text, encoding="utf-8", newline="\n")
            time.sleep(0.35)
            recs = _parse_fasta(dest)
            if not recs:
                raise RuntimeError(f"Empty FASTA for {acc}")
            return recs[0][1]
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching sentinel marker {acc}: {last_err}")


def load_local_vectors(vec_dir, max_total_bp=250_000):
    """Loads up to `max_total_bp` from local `data/ref_genomes/vectors/*.fa*`."""
    vec_dir = Path(vec_dir)
    if not vec_dir.exists():
        return []
    out = []
    total = 0
    for fp in sorted(vec_dir.rglob("*.fa*")):
        if not fp.is_file() or fp.name.endswith((".fai", ".amb", ".ann", ".bwt", ".pac", ".sa")):
            continue
        for rid, seq in _parse_fasta(fp):
            if not seq or total >= max_total_bp:
                break
            take = seq[:max_total_bp - total]
            out.append((rid, take))
            total += len(take)
        if total >= max_total_bp:
            break
    return out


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


def build_sentinel_bundle(entries, out_dir, humans=DEFAULT_HUMANS, k=25, dust=2.0, skip_mask=False):
    """Masks `entries = [(bucket, acc, seq), ...]` against human refs and writes JSON + FASTA + summary."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    masked_bp_by_id = {}
    if skip_mask:
        final_entries = [(b, a, s, 0) for b, a, s in entries]
    else:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import mask_library as ml
        genomes = [(ROOT / h).resolve() for h in humans]
        for g in genomes:
            if not g.exists():
                raise SystemExit(f"Missing human reference: {g}")
        lib_records = [(f"{b}|{a}", s.encode("ascii")) for b, a, s in entries]
        lib = ml.Library(lib_records, k, dust)
        print(f"Masking {len(entries)} sentinel markers ({lib.kmers.size:,} distinct {k}-mers) against {len(genomes)} human reference(s) ...", file=sys.stderr, flush=True)
        t0 = time.monotonic()
        copies, _first_at, _bases = ml.scan_genomes(lib, genomes, chunk_bases=1_000_000)
        print(f"  human scan finished in {time.monotonic() - t0:.1f} s", file=sys.stderr, flush=True)
        final_entries = []
        for (b, a, s), starts, ids in zip(entries, lib.starts, lib.ids):
            hit = copies[ids] > 0
            mseq, mbp = _apply_mask(s, starts, hit, k)
            final_entries.append((b, a, mseq, mbp))
            masked_bp_by_id[f"{b}|{a}"] = mbp

    idx_map = {}
    summary_buckets = {}
    fa_path = out_dir / "sentinel_markers.fa"
    with open(fa_path, "w", encoding="utf-8", newline="\n") as fh:
        for b, a, mseq, mbp in final_entries:
            idx_map.setdefault(b, []).append(mseq)
            fh.write(f">SENTINEL_{b}|{a}\n{mseq}\n")
            sb = summary_buckets.setdefault(b, {"markers": 0, "bases": 0, "masked_bases": 0})
            sb["markers"] += 1
            sb["bases"] += len(mseq)
            sb["masked_bases"] += mbp

    (out_dir / "sentinel_index.json").write_text(json.dumps(idx_map) + "\n", encoding="utf-8")
    summary = {
        "buckets": len(idx_map),
        "total_markers": len(final_entries),
        "total_bases": sum(sb["bases"] for sb in summary_buckets.values()),
        "total_masked_bases": sum(sb["masked_bases"] for sb in summary_buckets.values()),
        "k": k,
        "masked_against": [] if skip_mask else list(humans),
        "by_bucket": summary_buckets,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_sentinel_index")
    parser.add_argument("--out", default="data/ref_genomes/sentinel")
    parser.add_argument("--vectors-dir", default="data/ref_genomes/vectors")
    parser.add_argument("--human", nargs="+", default=DEFAULT_HUMANS)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--dust", type=float, default=2.0)
    parser.add_argument("--skip-mask", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    out_dir = (ROOT / args.out).resolve()
    if args.dry_run:
        print(json.dumps({
            "buckets": sorted(list(SENTINEL_SPECS) + ["vector"]),
            "ncbi_markers": sum(len(v) for v in SENTINEL_SPECS.values()),
            "out": str(out_dir),
        }, indent=2))
        return 0

    cache_dir = out_dir / "sources" / "ncbi"
    entries = []
    total_ncbi = sum(len(v) for v in SENTINEL_SPECS.values())
    done = 0
    for bucket, specs in SENTINEL_SPECS.items():
        for acc, _lbl, slc in specs:
            done += 1
            print(f"  [{done}/{total_ncbi}] {bucket}: {acc} ({'60kb' if slc else 'full'}) ...", file=sys.stderr, flush=True)
            seq = _fetch_marker(acc, slc, cache_dir)
            entries.append((bucket, acc, seq))

    for vid, vseq in load_local_vectors(ROOT / args.vectors_dir, max_total_bp=250_000):
        entries.append(("vector", vid, vseq))

    summary = build_sentinel_bundle(entries, out_dir, humans=args.human, k=args.k, dust=args.dust, skip_mask=args.skip_mask)
    print(f"Wrote {summary['buckets']} buckets / {summary['total_markers']} markers ({summary['total_bases']:,} bp, {summary['total_masked_bases']:,} N-masked) to {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
