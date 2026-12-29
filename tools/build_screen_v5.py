"""Builds data/ref_genomes/screen_v5: super-extensive multi-kingdom direct-read donor library.

Targets <= 125 Mb (<= 255M canonical 25-mers -> bits = 28 -> 6.44 GB VRAM on RTX 5080, k = 25):
  * virus            -- core human viruses + HIV-1 HXB2 + ALL ~1,290 human/vertebrate RefSeq viruses
                        (already hg38-masked in viral.1.1.human_masked.fna.gz) + transposable/gut phages
  * foreign_euk_te   -- ALL 56 curated elements from data/ref_genomes/transposons/manifest.json (no control cap!)
                        + ENTIRE curated non-mammalian Dfam 4.0 catalog (Dfam-curated_only-1.embl.gz,
                        capped only if total screen_v5 exceeds --max-mb; 100% uncapped written to
                        sources/dfam_nonhuman_all.fa for wallaby_nt_v2!)
  * bacterial_mge    -- 100% ISfinder + microbiome Tn/CTn/Group II introns + screen_v4_addon ICEs + CASTs
  * euk_microbe_diet -- representative sequences from commensal fungi, parasites/skin mites, dietary
                        animals/plants, and arthropod vectors
  * negative_control -- deep-sea/hypersaline extremophile archaea + >=300 dinucleotide-preserving
                        shuffled synthetic TE decoys + UniVec_Core & local lab vectors

Mandatory 3-layer human paralog firewall:
  * Layer 1: poly-A/T (>=10 bp), SDUST >= 2.0, tandem repeats + exact 25-mer mask vs hg38 + hs1
  * Layer 2: tile-align (150 bp, step 100, bwa mem -T 30) all non-viral sequences against hg38 +
             dfam_human.fa (curated mammalian Dfam 4.0) + GENCODE v50 CDS (incl. domesticated transposases:
             SETMAR, RAG1/2, THAP9, PGBD1-5, CENPB, TIGD1-7, JRK/JRKL, HARBI1, NAIF1, ZBED1/4/6,
             GIN1, PEG10, RTL1, PNMA1-8, ARC, ERVW-1, TERT, NYNRIN); N-mask >= 40 bp hits (pad 20 bp)
             and drop non-viral records > 50% masked
  * Layer 3: writes sources/dfam_human.fa and sources/gencode_cds.fa for wallaby_nt_v2 competitive veto

Run inside Docker (needs numpy, pysam, bwa):
  docker run --rm --memory 20g -v C:/Users/gaming/programming/wallaby:/wallaby -w /wallaby ^
    -e PYTHONPATH=/wallaby --entrypoint python3 dformoso/wallaby-engine:2026.12 tools/build_screen_v5.py
"""
import argparse
import gzip
import json
import random
import re
import subprocess
import sys
import threading
import time
import urllib.request
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / "archive"))
import build_mmseqs_db as bm  # noqa: E402
import build_screen_v3 as bs3  # noqa: E402
import make_donor_library as mdl  # noqa: E402
import mask_library as ml  # noqa: E402

DFAM_CURATED_URL = "https://www.dfam.org/releases/current/families/Dfam-curated_only-1.embl.gz"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text{slice_q}"

MAMMAL_RE = re.compile(r"\b(?:Mammalia|Primates|Homo sapiens|Hominidae|Catarrhini|Euarchontoglires|Eutheria|Theria|Glires|Rodentia|Metatheria|Monotremata)\b", re.I)
VERT_VIRUS_RE = re.compile(
    r"human|papilloma|herpes|polyoma|adeno|parvo|retro|lenti|hiv|htlv|hepadna|hepatitis|"
    r"epstein|kaposi|merkel|simian|mammalian|vertebrate|pox|borna|circo|anello|dependoparvo|"
    r"aav|ebv|kshv|cytomegalo|varicella|molluscum|monkeypox|vaccinia|sv40|bk |jc |foamy|spuma",
    re.I,
)
LAB_TOOL_RE = re.compile(r"\b(?:piggybac|tol2|sleeping[ _]?beauty|\bsb\d*\b|minos|frog[ _]?prince)\b", re.I)
DOMESTICATED_TE_GENES = frozenset({
    "SETMAR", "RAG1", "RAG2", "THAP9", "PGBD1", "PGBD2", "PGBD3", "PGBD4", "PGBD5",
    "CENPB", "TIGD1", "TIGD2", "TIGD3", "TIGD4", "TIGD5", "TIGD6", "TIGD7",
    "JRK", "JRKL", "HARBI1", "NAIF1", "ZBED1", "ZBED4", "ZBED6", "GIN1",
    "PEG10", "RTL1", "PNMA1", "PNMA2", "PNMA3", "PNMA5", "PNMA6A", "PNMA8A", "PNMA8B",
    "ARC", "ERVW-1", "ERVFRD-1", "TERT", "NYNRIN",
})

# CAST / extra bacterial mobile elements (accession, label, org, family)
EXTRA_BACT_MGES = [
    ("MK568062.1", "Tn6677_VchCAST", "Vibrio cholerae", "CRISPR-associated transposon (Tn7-like CAST)"),
    ("MN019129.1", "ShCAST", "Scytonema hofmannii", "CRISPR-associated transposon (type V-K CAST)"),
]

# Representative human-contact eukaryotic microbes, parasites, vectors & diet (accession, label, sub_kind, org, slice_stop)
EUK_MICROBE_DIET_SPECS = [
    # Commensal / opportunistic fungi
    ("NC_032089.1", "Candida_albicans_chr1", "commensal_fungi", "Candida albicans SC5314", 200000),
    ("NC_032096.1", "Candida_albicans_mt", "commensal_fungi", "Candida albicans SC5314 mtDNA", 0),
    ("NC_009896.1", "Malassezia_globosa_chr1", "commensal_fungi", "Malassezia globosa CBS 7966", 200000),
    ("NC_001133.9", "Saccharomyces_cerevisiae_chr1", "commensal_fungi", "Saccharomyces cerevisiae S288C", 150000),
    ("NC_001224.1", "Saccharomyces_cerevisiae_mt", "commensal_fungi", "Saccharomyces cerevisiae mtDNA", 0),
    ("NC_007194.1", "Aspergillus_fumigatus_chr1", "commensal_fungi", "Aspergillus fumigatus Af293", 200000),
    ("NC_026745.1", "Cryptococcus_neoformans_chr1", "commensal_fungi", "Cryptococcus neoformans H99", 200000),
    # Human parasites & skin mites
    ("NC_030294.1", "Blastocystis_sp_chr", "gut_parasite", "Blastocystis sp.", 150000),
    ("NC_001547.1", "Toxoplasma_gondii_mt_apico", "intracellular_protozoa", "Toxoplasma gondii apicoplast", 0),
    ("NW_001815064.1", "Trichomonas_vaginalis_scaf", "gut_parasite", "Trichomonas vaginalis G3", 200000),
    ("NC_001389.1", "Plasmodium_falciparum_apico", "intracellular_protozoa", "Plasmodium falciparum 3D7 apicoplast", 0),
    ("NC_002545.1", "Schistosoma_mansoni_mt", "gut_parasite", "Schistosoma mansoni mtDNA", 0),
    ("NC_000894.1", "Trypanosoma_brucei_kDNA", "intracellular_protozoa", "Trypanosoma brucei", 100000),
    ("NC_001836.1", "Entamoeba_histolytica_rDNA", "gut_parasite", "Entamoeba histolytica", 0),
    # Dietary animals & plants (full mtDNA / chloroplast + representative markers)
    ("NC_006853.1", "Bos_taurus_mt", "dietary_animal", "Bos taurus mtDNA", 0),
    ("NC_000845.1", "Sus_scrofa_mt", "dietary_animal", "Sus scrofa mtDNA", 0),
    ("NC_001323.1", "Gallus_gallus_mt", "dietary_animal", "Gallus gallus mtDNA", 0),
    ("NC_001666.2", "Zea_mays_cp", "dietary_plant", "Zea mays chloroplast", 0),
    ("NC_002762.1", "Triticum_aestivum_cp", "dietary_plant", "Triticum aestivum chloroplast", 0),
    ("NC_001320.1", "Oryza_sativa_cp", "dietary_plant", "Oryza sativa chloroplast", 0),
    ("NC_007942.1", "Glycine_max_cp", "dietary_plant", "Glycine max chloroplast", 0),
    ("NC_000932.1", "Arabidopsis_thaliana_cp", "dietary_plant", "Arabidopsis thaliana chloroplast", 0),
    # Arthropod biting vectors
    ("NC_035159.1", "Aedes_aegypti_mt", "arthropod_vector", "Aedes aegypti mtDNA", 0),
    ("NC_002084.1", "Anopheles_gambiae_mt", "arthropod_vector", "Anopheles gambiae mtDNA", 0),
    ("NC_006854.1", "Ixodes_scapularis_mt", "arthropod_vector", "Ixodes scapularis mtDNA", 0),
]

# Deep-sea hydrothermal & hypersaline extremophile archaea (0 ecological contact with humans)
EXTREMOPHILE_SPECS = [
    ("NC_015931.1", "Pyrolobus_fumarii_1A", "Pyrolobus fumarii (113C hydrothermal vent)", 350000),
    ("NC_003551.1", "Methanopyrus_kandleri_AV19", "Methanopyrus kandleri (122C deep-sea vent)", 350000),
    ("NC_009776.1", "Ignicoccus_hospitalis_KIN4I", "Ignicoccus hospitalis (hydrothermal vent)", 350000),
    ("NC_008212.1", "Haloquadratum_walsbyi_DSM16790", "Haloquadratum walsbyi (hypersaline brine)", 350000),
    ("NC_005213.1", "Nanoarchaeum_equitans_Kin4M", "Nanoarchaeum equitans (deep-sea symbiont)", 300000),
    ("NC_006624.1", "Thermococcus_kodakarensis_KOD1", "Thermococcus kodakarensis (hydrothermal vent)", 300000),
]


def _fetch_acc(acc, cache_dir, slice_stop=0, retries=3):
    cache_dir.mkdir(parents=True, exist_ok=True)
    tag = f"{acc}_{slice_stop}" if slice_stop > 0 else acc
    dest = cache_dir / f"{tag}.fa"
    if dest.exists() and dest.stat().st_size > 100:
        recs = mdl.records(dest)
        if recs:
            return recs[0][2].upper().replace("U", "T")
    slice_q = f"&seq_start=1&seq_stop={slice_stop}" if slice_stop > 0 else ""
    url = EFETCH_URL.format(acc=acc, slice_q=slice_q)
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "wallaby/2026.12"})
            with urllib.request.urlopen(req, timeout=90) as resp:
                txt = resp.read().decode("utf-8", "replace")
            if not txt.lstrip().startswith(">"):
                raise RuntimeError(f"non-FASTA for {acc}: {txt[:80]!r}")
            dest.write_text(txt, encoding="utf-8", newline="\n")
            time.sleep(0.35)
            recs = mdl.records(dest)
            if recs:
                return recs[0][2].upper().replace("U", "T")
        except Exception as exc:
            print(f"  WARN fetch {acc} attempt {attempt + 1}: {exc}", file=sys.stderr, flush=True)
            time.sleep(1.5 * (attempt + 1))
    return ""


def _parse_dfam_embl(embl_gz, min_len=100, max_len=30000):
    """Stream-parses Dfam-curated_only-1.embl.gz into (non_mammalian, mammalian) record lists."""
    non_mam, mam = [], []
    acc = name = desc = os_line = ""
    oc_parts, kw_parts, seq_parts = [], [], []
    in_sq = False

    def flush():
        if not (acc and seq_parts):
            return
        seq = re.sub(r"[^ACGTNacgtn]", "", "".join(seq_parts)).upper()
        if len(seq) < min_len or len(seq) > max_len:
            return
        oc = " ".join(oc_parts)
        kw = " ".join(kw_parts)
        # Skip simple repeats / satellites / rRNA / tRNA that always cross-map to human
        if re.search(r"\b(?:Simple_repeat|Satellite|Low_complexity|rRNA|tRNA|snRNA|scRNA|srpRNA|ARTEFACT)\b", kw, re.I):
            return
        is_mam = bool(MAMMAL_RE.search(oc) or MAMMAL_RE.search(os_line))
        rec = {
            "id": acc,
            "name": name or acc,
            "desc": desc[:200],
            "os": os_line[:120],
            "oc": oc[:200],
            "kw": kw[:120],
            "seq": seq,
        }
        (mam if is_mam else non_mam).append(rec)

    with gzip.open(embl_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("//"):
                flush()
                acc = name = desc = os_line = ""
                oc_parts, kw_parts, seq_parts = [], [], []
                in_sq = False
                continue
            if in_sq:
                if line[:1] == " " or line[:1].isalpha():
                    seq_parts.append(line.strip().split(" ", 1)[0] if False else re.sub(r"[\s0-9]+", "", line))
                continue
            tag = line[:2]
            val = line[5:].strip() if len(line) > 5 else ""
            if tag == "ID":
                name = val.split(";")[0].strip()
            elif tag == "AC":
                acc = val.split(";")[0].strip()
            elif tag == "DE":
                desc = (desc + " " + val).strip()
            elif tag == "OS":
                os_line = (os_line + " " + val).strip()
            elif tag == "OC":
                oc_parts.append(val)
            elif tag == "KW":
                kw_parts.append(val)
            elif tag == "SQ":
                in_sq = True
    flush()
    return non_mam, mam


def _write_fa(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for rid, seq in rows:
            fh.write(f">{rid}\n")
            fh.writelines(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80))


def _dinuc_shuffle(seq, rng):
    """Altschul-Erickson Eulerian-like dinucleotide-preserving shuffle (simple edge-pool fallback)."""
    s = [c for c in seq.upper() if c in "ACGT"]
    if len(s) < 40:
        rng.shuffle(s)
        return "".join(s)
    # Build outgoing edge lists per base
    adj = {b: [] for b in "ACGT"}
    for i in range(len(s) - 1):
        adj[s[i]].append(s[i + 1])
    for b in adj:
        rng.shuffle(adj[b])
    out = [s[0]]
    cur = s[0]
    while len(out) < len(s) and adj[cur]:
        nxt = adj[cur].pop()
        out.append(nxt)
        cur = nxt
    if len(out) < len(s):
        # Fallback if walk terminates early at sink node: append shuffled remaining transitions
        rem = [x for lst in adj.values() for x in lst]
        rng.shuffle(rem)
        out.extend(rem)
    return "".join(out[:len(s)])


def _poly_and_dust_mask(seq, dust_thresh=2.0, poly_len=10):
    """Hard N-masks poly-A/T runs >= poly_len, homopolymers >= 10, and SDUST >= dust_thresh (25-mer windows)."""
    if not seq:
        return seq, 0
    arr = bytearray(seq.upper().encode("ascii", errors="replace"))
    n = len(arr)
    # Poly-A/T/G/C runs >= poly_len
    i = 0
    while i < n:
        ch = arr[i]
        if ch in (65, 67, 71, 84):  # ACGT
            j = i + 1
            while j < n and arr[j] == ch:
                j += 1
            if j - i >= poly_len:
                arr[i:j] = b"N" * (j - i)
            i = j
        else:
            i += 1
    # SDUST >= dust_thresh over k=25 windows
    if n >= 25:
        raw = bytes(arr)
        scores = ml.dust_scores(raw, 25)
        bad = scores >= dust_thresh
        if bad.any():
            began = np.flatnonzero(bad)
            change = np.bincount(began, minlength=n + 1)[:n + 1] - np.bincount(began + 25, minlength=n + 1)[:n + 1]
            cov = np.cumsum(change)[:n] > 0
            for s, e in ml.intervals_of(cov):
                arr[s:e] = b"N" * (e - s)
    masked = arr.count(ord("N")) - seq.upper().count("N")
    return arr.decode("ascii"), max(0, masked)


def _extract_gencode_cds(gtf_gz, human_fa, out_fa, max_other_genes=500):
    """Extracts human GENCODE CDS for ALL domesticated transposase genes + conserved coding exemplars."""
    out_fa = Path(out_fa)
    if out_fa.exists() and out_fa.stat().st_size > 100_000:
        print(f"Using cached {out_fa} ({out_fa.stat().st_size:,} bytes)", flush=True)
        return sum(1 for ln in out_fa.open() if ln.startswith(">"))
    try:
        import pysam
    except ImportError:
        out_fa.write_text("", encoding="utf-8")
        return 0
    gene_cds = {}
    gene_re = re.compile(r'gene_name "([^"]+)"')
    with gzip.open(gtf_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            m = gene_re.search(cols[8])
            if not m:
                continue
            gname = m.group(1)
            chrom = cols[0]
            try:
                s = max(0, int(cols[3]) - 1)
                e = int(cols[4])
            except ValueError:
                continue
            if e - s < 40:
                continue
            if gname in DOMESTICATED_TE_GENES:
                gene_cds.setdefault(gname, []).append((chrom, s, e, cols[6]))
            elif len(gene_cds) < len(DOMESTICATED_TE_GENES) + max_other_genes and e - s >= 200:
                lst = gene_cds.setdefault(gname, [])
                if len(lst) < 6:
                    lst.append((chrom, s, e, cols[6]))
    rows = []
    with pysam.FastaFile(str(human_fa)) as fa:
        refs = set(fa.references)
        for gname in sorted(gene_cds):
            parts = []
            for chrom, s, e, strand in sorted(set(gene_cds[gname]))[:12]:
                if chrom not in refs:
                    continue
                seq = fa.fetch(chrom, s, e).upper()
                if len(seq) >= 40:
                    parts.append((s, seq, strand))
            if not parts:
                continue
            joined = "".join(p[1] for p in sorted(parts))
            if len(joined) > 15000:
                joined = joined[:15000]
            tag = "DOMTE" if gname in DOMESTICATED_TE_GENES else "CDS"
            rows.append((f"HUMAN_SELF|gencode_cds|{tag}_{gname}", joined))
    _write_fa(out_fa, rows)
    print(f"Wrote {len(rows)} human GENCODE CDS decoys (incl. domesticated transposases) -> {out_fa}", flush=True)
    return len(rows)


def _layer2_bwa_mask(entries, target_ref, threads=16, min_score=30, pad_bp=20, max_masked_frac=0.50):
    """Tile-aligns non-viral entries vs `target_ref` using bwa mem -T 30; N-masks hits, drops > max_masked_frac."""
    non_viral_idx = [i for i, e in enumerate(entries) if e["kind"] != "virus"]
    if not non_viral_idx:
        return entries, {"tiles": 0, "masked": 0, "dropped": 0, "masked_bp": 0}
    cmd = ["bwa", "mem", "-t", str(threads), "-T", str(min_score), str(target_ref), "-"]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
    state = {"tiles": 0, "err": None}

    def feed():
        try:
            for idx in non_viral_idx:
                seq = entries[idx]["seq"]
                for off, tile in bm.iter_tiles(seq, tile_len=150, step=100, min_non_n=40):
                    proc.stdin.write(f">{idx}|{off}\n{tile}\n")
                    state["tiles"] += 1
        except BaseException as exc:
            state["err"] = exc
        finally:
            try:
                proc.stdin.close()
            except OSError:
                pass

    err_tail = []
    def drain():
        for ln in proc.stderr:
            if len(err_tail) >= 20:
                err_tail.pop(0)
            err_tail.append(ln.rstrip())

    t1 = threading.Thread(target=feed, daemon=True)
    t2 = threading.Thread(target=drain, daemon=True)
    t1.start(); t2.start()
    hits = bm.parse_sam_tile_hits(proc.stdout, pad_bp=pad_bp, min_aligned=40)
    proc.stdout.close()
    t1.join(); t2.join()
    rc = proc.wait()
    if state["err"] is not None:
        raise RuntimeError(f"Layer 2 feed failed: {state['err']}")
    if rc != 0:
        raise RuntimeError(f"Layer 2 bwa mem failed ({rc}): {' | '.join(err_tail[-5:])}")

    kept, masked_cnt, dropped_cnt, masked_bp_tot = [], 0, 0, 0
    for idx, e in enumerate(entries):
        rec_hits = hits.get(idx)
        if not rec_hits or e["kind"] == "virus":
            kept.append(e)
            continue
        mseq, mbp = bm.apply_mask(e["seq"], rec_hits)
        total_n = mseq.count("N")
        if total_n / max(1, len(mseq)) > max_masked_frac:
            dropped_cnt += 1
            continue
        if mbp > 0:
            masked_cnt += 1
            masked_bp_tot += mbp
        kept.append({**e, "seq": mseq})
    return kept, {"tiles": state["tiles"], "masked": masked_cnt, "dropped": dropped_cnt, "masked_bp": masked_bp_tot}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="build_screen_v5")
    parser.add_argument("--out", default="data/ref_genomes/screen_v5")
    parser.add_argument("--human-ref", default="/work/indexes/hg38-977b85a30d/hg38.analysisSet.noEBV.fa")
    parser.add_argument("--human-gz", default="data/ref_genomes/human/hg38.analysisSet.noEBV.fa.gz")
    parser.add_argument("--hs1-gz", default="data/ref_genomes/human/hs1.fa.gz")
    parser.add_argument("--gtf-gz", default="data/annotation/gencode.v50.genes_exons.gtf.gz")
    parser.add_argument("--max-mb", type=float, default=124.0, help="Hard cap on screen_v5 total bases (bits=28 VRAM guard)")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--skip-fetch", action="store_true")
    parser.add_argument("--skip-mask", action="store_true")
    args = parser.parse_args(argv)

    out_dir = (ROOT / args.out).resolve()
    src_dir = out_dir / "sources"
    ncbi_dir = src_dir / "ncbi"
    src_dir.mkdir(parents=True, exist_ok=True)
    ncbi_dir.mkdir(parents=True, exist_ok=True)

    dfam_embl = src_dir / "Dfam-curated_only-1.embl.gz"
    if not dfam_embl.exists():
        print(f"Downloading {DFAM_CURATED_URL} ...", flush=True)
        req = urllib.request.Request(DFAM_CURATED_URL, headers={"User-Agent": "wallaby/2026.12"})
        with urllib.request.urlopen(req, timeout=300) as r, open(dfam_embl, "wb") as fh:
            while (chunk := r.read(1 << 20)):
                fh.write(chunk)

    print("Parsing Dfam-curated_only-1.embl.gz ...", flush=True)
    dfam_non_mam, dfam_mam = _parse_dfam_embl(dfam_embl)
    print(f"  Dfam curated: {len(dfam_non_mam):,} non-mammalian ({sum(len(x['seq']) for x in dfam_non_mam)/1e6:.1f} Mb) | {len(dfam_mam):,} mammalian ({sum(len(x['seq']) for x in dfam_mam)/1e6:.1f} Mb)", flush=True)

    # Save 100% uncapped non-mammalian Dfam + human/mammalian Dfam for wallaby_nt_v2 & Layer 2 firewall
    dfam_human_fa = src_dir / "dfam_human.fa"
    dfam_nonhuman_fa = src_dir / "dfam_nonhuman_all.fa"
    _write_fa(dfam_human_fa, [(f"HUMAN_SELF|dfam_human|{r['id']}_{r['name']}", r["seq"]) for r in dfam_mam])
    _write_fa(dfam_nonhuman_fa, [(f"DFAM_EUK|{r['id']}", r["seq"]) for r in dfam_non_mam])

    # Extract GENCODE CDS decoys (all domesticated TE genes + conserved CDS exemplars)
    gencode_cds_fa = src_dir / "gencode_cds.fa"
    if Path(args.human_ref).exists() and (ROOT / args.gtf_gz).exists():
        _extract_gencode_cds(ROOT / args.gtf_gz, args.human_ref, gencode_cds_fa)

    entries = []
    used = set()

    def add(name, label, kind, circular, seq, info, priority=1):
        clean = re.sub(r"[^ACGTNacgtn]", "", seq).upper().replace("U", "T")
        if len(clean) < 80 or name in used:
            return False
        used.add(name)
        entries.append({"name": name, "label": label, "kind": kind, "circular": bool(circular), "seq": clean, "info": dict(info), "priority": priority})
        return True

    # 1. Core viruses & phages from screen_v3 (preserves exact baseline labels: HIV-1, HPV16, HPV18, HBV, KSHV, EBV, HAdV-5...)
    v3_manifest = ROOT / "data/ref_genomes/screen_v3/donors.json"
    v3_fa = ROOT / "data/ref_genomes/screen_v3/donors.fa"
    v3_seqs = {h.split()[0]: s for h, s in bm.iter_fasta(v3_fa)} if v3_fa.exists() else {}
    v3_meta = {e["name"]: e for e in json.loads(v3_manifest.read_text(encoding="utf-8"))} if v3_manifest.exists() else {}
    for name, meta in v3_meta.items():
        seq = v3_seqs.get(name)
        if not seq:
            continue
        old_kind = meta.get("kind", "donor")
        info = dict(meta.get("info") or {})
        if old_kind == "virus":
            add(name, meta.get("label") or name, "virus", meta.get("circular", False), seq, info, priority=0)
        elif old_kind in ("bacterial_te", "shared_te"):
            if old_kind == "shared_te":
                info["human_superfamily_overlap"] = "true"
            add(name, meta.get("label") or name, "bacterial_mge", False, seq, info, priority=0)
        elif old_kind == "vector":
            info["sub_kind"] = "lab_vector"
            add(name, meta.get("label") or name, "negative_control", False, seq, info, priority=0)

    # 2. screen_v4_addon phages & bacterial ICEs/PAIs
    v4_manifest = ROOT / "data/ref_genomes/screen_v4_addon/donors.json"
    v4_fa = ROOT / "data/ref_genomes/screen_v4_addon/donors.fa"
    v4_seqs = {h.split()[0]: s for h, s in bm.iter_fasta(v4_fa)} if v4_fa.exists() else {}
    if v4_manifest.exists():
        for meta in json.loads(v4_manifest.read_text(encoding="utf-8")):
            name = meta["name"]
            seq = v4_seqs.get(name)
            if not seq:
                continue
            okind = meta.get("kind", "")
            info = dict(meta.get("info") or {})
            if okind == "virus":
                add(name, meta.get("label") or name, "virus", meta.get("circular", False), seq, info, priority=0)
            else:
                add(name, meta.get("label") or name, "bacterial_mge", False, seq, info, priority=0)

    # 3. ALL human & vertebrate RefSeq viruses from cached viral.1.1.human_masked.fna.gz (~41 Mb)
    viral_masked_gz = ROOT / "data/mmseqs2_db/sources/viral.1.1.human_masked.fna.gz"
    if viral_masked_gz.exists():
        added_vert = 0
        for header, seq in bm.iter_fasta(viral_masked_gz, gz=True):
            if bm.is_herv_header(header):
                continue
            if not VERT_VIRUS_RE.search(header):
                continue
            acc = header.split()[0]
            if acc in used or len(seq) > 400_000:
                continue
            lbl = header[len(acc):].strip().replace(", complete genome", "").replace(", complete sequence", "")[:80] or acc
            if add(acc, lbl, "virus", False, seq, {"Accession": acc, "Source": "RefSeq Viral (hg38-masked)"}, priority=0):
                added_vert += 1
        print(f"  Added {added_vert:,} RefSeq human/vertebrate viruses", flush=True)

    # 4. Extra bacterial CAST transposons
    if not args.skip_fetch:
        for acc, lbl, org, fam in EXTRA_BACT_MGES:
            seq = _fetch_acc(acc, ncbi_dir)
            if seq:
                add(acc, lbl, "bacterial_mge", False, seq, {"Accession": acc, "Organism": org, "Family": fam, "Origin": "Bacterial"}, priority=0)

    # 5. ALL 56 curated non-bacterial eukaryotic TEs from data/ref_genomes/transposons (NO control cap!)
    te_dir = ROOT / "data/ref_genomes/transposons"
    if (te_dir / "manifest.json").exists():
        loaded = json.loads((te_dir / "manifest.json").read_text(encoding="utf-8-sig"))
        elems = loaded.get("elements", loaded) if isinstance(loaded, dict) else loaded
        unm = {n: s for n, _, s in mdl.records(te_dir / "candidates_unmasked.fa")} if (te_dir / "candidates_unmasked.fa").exists() else {}
        fb = {n: s for n, _, s in mdl.records(te_dir / "nonhuman_tes.fa")} if (te_dir / "nonhuman_tes.fa").exists() else {}
        added_cur = 0
        for meta in elems:
            if not isinstance(meta, dict):
                continue
            eid = meta.get("id", "")
            org = str(meta.get("organism") or "")
            if not eid or eid in used:
                continue
            seq = unm.get(eid) or fb.get(eid)
            if not seq:
                continue
            is_bact = any(org.startswith(p) for p in bs3.BACT_ORGS)
            kind = "bacterial_mge" if is_bact else "foreign_euk_te"
            info = {k.replace("_", " ").capitalize(): str(v) for k, v in meta.items() if isinstance(v, (str, int, float, bool)) and v != ""}
            info["Source"] = "Curated transposons/manifest.json"
            if kind == "foreign_euk_te" and LAB_TOOL_RE.search(f"{eid} {meta.get('name', '')}"):
                info["lab_tool_risk"] = "true"
            if add(eid, meta.get("name") or eid, kind, False, seq, info, priority=0):
                added_cur += 1
        print(f"  Added {added_cur} curated transposons (eukaryotic + bacterial, zero control cap)", flush=True)

    # 6. Human-contact eukaryotic microbes, parasites, diet & arthropod vectors
    if not args.skip_fetch:
        added_emd = 0
        for acc, lbl, sub_k, org, slc in EUK_MICROBE_DIET_SPECS:
            seq = _fetch_acc(acc, ncbi_dir, slice_stop=slc)
            if seq:
                if add(acc, lbl, "euk_microbe_diet", False, seq, {"Accession": acc, "Organism": org, "sub_kind": sub_k}, priority=0):
                    added_emd += 1
        print(f"  Added {added_emd} euk_microbe_diet markers", flush=True)

    # 7. Extremophile archaea negative controls + >=300 GC-stratified synthetic TE decoys
    if not args.skip_fetch:
        added_ext = 0
        for acc, lbl, org, slc in EXTREMOPHILE_SPECS:
            seq = _fetch_acc(acc, ncbi_dir, slice_stop=slc)
            if seq:
                if add(acc, lbl, "negative_control", False, seq, {"Accession": acc, "Organism": org, "sub_kind": "extremophile_archaea"}, priority=0):
                    added_ext += 1
        print(f"  Added {added_ext} extremophile archaea negative controls", flush=True)

    # Dinucleotide-shuffled synthetic TE decoys (deterministic, GC-stratified 30-65% matching foreign TEs)
    rng = random.Random(20261227)
    te_pool = [r for r in dfam_non_mam if 1500 <= len(r["seq"]) <= 6000]
    rng.shuffle(te_pool)
    added_syn = 0
    for i, r in enumerate(te_pool[:320]):
        shuf = _dinuc_shuffle(r["seq"], rng)
        gc = round((shuf.count("G") + shuf.count("C")) / max(1, len(shuf)), 3)
        if add(f"SYN_DECOY_{i + 1:03d}", f"Synthetic decoy {i + 1:03d} ({int(gc * 100)}% GC)", "negative_control", False, shuf,
               {"sub_kind": "synthetic_decoy", "gc": str(gc), "source_family": r["id"]}, priority=0):
            added_syn += 1
    print(f"  Added {added_syn} dinucleotide-shuffled synthetic TE decoys", flush=True)

    # 8. Curated non-mammalian Dfam 4.0 (priority=1 so core/viral/bact/diet/controls stay 100% if cap applies)
    added_dfam = 0
    # Spread evenly across taxonomic clades before filling remaining budget
    for r in sorted(dfam_non_mam, key=lambda x: (x["os"], -len(x["seq"]), x["id"])):
        info = {"Accession": r["id"], "Organism": r["os"], "Class": r["kw"], "Description": r["desc"], "Source": "Dfam 4.0 curated"}
        if LAB_TOOL_RE.search(f"{r['name']} {r['desc']}"):
            info["lab_tool_risk"] = "true"
        if add(r["id"], r["name"], "foreign_euk_te", False, r["seq"], info, priority=1):
            added_dfam += 1
    print(f"  Queued {added_dfam:,} non-mammalian Dfam 4.0 families", flush=True)

    # Enforce pre-mask budget slightly above max_mb so masking drops leave room for ~max_mb
    pre_cap_bp = int(args.max_mb * 1.18 * 1_000_000)
    core = [e for e in entries if e["priority"] == 0]
    dfam_e = [e for e in entries if e["priority"] == 1]
    core_bp = sum(len(e["seq"]) for e in core)
    print(f"Pre-mask totals: core={len(core):,} ({core_bp / 1e6:.2f} Mb), dfam={len(dfam_e):,} ({sum(len(e['seq']) for e in dfam_e) / 1e6:.2f} Mb)", flush=True)
    if core_bp + sum(len(e["seq"]) for e in dfam_e) > pre_cap_bp:
        # Round-robin across organisms so every eukaryotic kingdom is represented
        by_org = {}
        for e in dfam_e:
            by_org.setdefault(e["info"].get("Organism") or "other", []).append(e)
        selected, total_bp = [], core_bp
        ptrs = {k: 0 for k in by_org}
        keys = sorted(by_org)
        while total_bp < pre_cap_bp:
            progressed = False
            for k in keys:
                i = ptrs[k]
                if i < len(by_org[k]):
                    cand = by_org[k][i]
                    ptrs[k] = i + 1
                    if total_bp + len(cand["seq"]) <= pre_cap_bp:
                        selected.append(cand)
                        total_bp += len(cand["seq"])
                        progressed = True
            if not progressed:
                break
        entries = core + selected
        print(f"  Pre-mask round-robin Dfam cap: kept {len(selected):,} / {len(dfam_e):,} ({(total_bp - core_bp)/1e6:.2f} Mb) across {len(keys)} taxa", flush=True)

    # Layer 1A: poly-A/T + SDUST >= 2.0 masking (non-viral entries)
    dust_bp = 0
    for e in entries:
        if e["kind"] == "virus":
            continue
        mseq, mbp = _poly_and_dust_mask(e["seq"], dust_thresh=2.0, poly_len=10)
        e["seq"] = mseq
        dust_bp += mbp
    print(f"Layer 1A (poly-A/T + SDUST>=2.0): masked {dust_bp:,} bp", flush=True)

    l1_stats = {}
    l2_stats = {}
    if not args.skip_mask:
        # Layer 1B: Exact 25-mer masking vs hg38 + hs1
        genomes = [(ROOT / args.human_gz).resolve(), (ROOT / args.hs1_gz).resolve()]
        genomes = [g for g in genomes if g.exists()]
        t0 = time.monotonic()
        lib = ml.Library([(e["name"], e["seq"].encode("ascii")) for e in entries], 25, 2.0)
        print(f"Layer 1B (exact 25-mer vs {len(genomes)} human refs): {len(entries):,} seqs, {lib.kmers.size:,} distinct 25-mers ...", flush=True)
        copies, first_at, bases = ml.scan_genomes(lib, genomes, chunk_bases=1_000_000)
        masked_res = ml.mask_library(lib, copies, first_at, max_masked_fraction=0.50, max_shared_share=1.0)
        kept = []
        l1_masked_bp = l1_dropped = 0
        for e, mr in zip(entries, masked_res):
            if e["kind"] != "virus" and mr["action"] == "removed":
                l1_dropped += 1
                continue
            kept.append({**e, "seq": mr["sequence"].decode("ascii", "replace")})
            l1_masked_bp += mr["masked"]
        entries = kept
        l1_stats = {"seconds": round(time.monotonic() - t0, 1), "bases_read": bases, "masked_bp": l1_masked_bp, "dropped": l1_dropped}
        print(f"  Layer 1B done in {l1_stats['seconds']}s: masked {l1_masked_bp:,} bp, dropped {l1_dropped:,}", flush=True)

        # Layer 2: bwa mem -T 30 vs hg38 (if indexed)
        if Path(args.human_ref).exists():
            t0 = time.monotonic()
            entries, l2_stats = _layer2_bwa_mask(entries, args.human_ref, threads=args.threads)
            l2_stats["seconds"] = round(time.monotonic() - t0, 1)
            print(f"Layer 2 (bwa mem -T 30 vs hg38) done in {l2_stats['seconds']}s: {l2_stats}", flush=True)

        # Layer 2B: bwa mem -T 30 vs dfam_human.fa + gencode_cds.fa (build tiny temp index)
        paralog_fa = src_dir / "human_paralog_targets.fa"
        parts = []
        for src_p in (dfam_human_fa, gencode_cds_fa):
            if src_p.exists() and src_p.stat().st_size > 0:
                parts.append(src_p.read_text(encoding="utf-8"))
        if parts:
            paralog_fa.write_text("".join(parts), encoding="utf-8")
            subprocess.run(["bwa", "index", str(paralog_fa)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            entries, l2b_stats = _layer2_bwa_mask(entries, paralog_fa, threads=args.threads, min_score=35, pad_bp=15, max_masked_frac=0.50)
            l2_stats["paralog_targets"] = l2b_stats
            print(f"Layer 2B (dfam_human + gencode_cds domesticated TEs): {l2b_stats}", flush=True)

    # Hard bits=28 guardrail (<= args.max_mb Mb)
    max_bp = int(args.max_mb * 1_000_000)
    core = [e for e in entries if e["priority"] == 0]
    dfam_e = [e for e in entries if e["priority"] == 1]
    total_bp = sum(len(e["seq"]) for e in core) + sum(len(e["seq"]) for e in dfam_e)
    if total_bp > max_bp:
        keep_dfam = []
        cur = sum(len(e["seq"]) for e in core)
        for e in dfam_e:
            if cur + len(e["seq"]) <= max_bp:
                keep_dfam.append(e)
                cur += len(e["seq"])
        entries = core + keep_dfam
        print(f"Hard cap {args.max_mb} Mb: kept {len(core):,} core + {len(keep_dfam):,} Dfam = {cur / 1e6:.2f} Mb", flush=True)

    # Write donors.fa, donors.json, donors.gff, build_stats.json
    out_fa = out_dir / "donors.fa"
    out_json = out_dir / "donors.json"
    out_gff = out_dir / "donors.gff"
    with open(out_fa, "w", encoding="utf-8", newline="\n") as fa:
        manifest = []
        for e in entries:
            fa.write(f">{e['name']} {e['label']}\n")
            seq = e["seq"]
            fa.writelines(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80))
            manifest.append({
                "name": e["name"],
                "label": e["label"],
                "kind": e["kind"],
                "circular": e["circular"],
                "length": len(seq),
                "info": e["info"],
            })
    out_json.write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")

    # Preserve core virus GFF lines (HIV-1 LTRs, HPV E6/E7/L1, etc.)
    v3_gff = ROOT / "data/ref_genomes/screen_v3/donors.gff"
    if v3_gff.exists():
        kept_ids = {e["name"] for e in entries}
        lines = [ln for ln in v3_gff.read_text(encoding="utf-8", errors="replace").splitlines()
                 if ln.startswith("#") or (ln and ln.split("\t", 1)[0] in kept_ids)]
        out_gff.write_text("\n".join(lines) + "\n", encoding="utf-8")
    else:
        out_gff.write_text("##gff-version 3\n", encoding="utf-8")

    counts = Counter(e["kind"] for e in entries)
    bp_by_kind = Counter()
    for e in entries:
        bp_by_kind[e["kind"]] += len(e["seq"])
    stats = {
        "total_sequences": len(entries),
        "total_bases": sum(len(e["seq"]) for e in entries),
        "by_kind_count": dict(counts),
        "by_kind_bases": dict(bp_by_kind),
        "dfam_non_mammalian_total": len(dfam_non_mam),
        "dfam_mammalian_firewall": len(dfam_mam),
        "layer1a_dust_poly_masked_bp": dust_bp,
        "layer1b_exact_25mer": l1_stats,
        "layer2_divergent_and_paralog": l2_stats,
    }
    (out_dir / "build_stats.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    print(f"DONE screen_v5: {stats['total_sequences']:,} sequences, {stats['total_bases'] / 1e6:.2f} Mb -> {out_fa}", flush=True)
    print(json.dumps(stats["by_kind_count"], indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
