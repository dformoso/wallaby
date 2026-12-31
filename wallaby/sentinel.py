"""Organism-flank contamination sentinel.

Screens unmapped or background reads against species-diagnostic marker sequences (e.g., mouse,
rat, yeast, Mycoplasma, reagent kitome bacteria, intracellular/mucosal/oral flora, and plasmid
backbones/UniVec). Real cross-species horizontal transfer places a foreign element inside human
DNA without bulk DNA from an unexpected donor organism; expected sample flora (e.g. oral bacteria
in saliva, gut anaerobes in colon) are flagged as elevated chimera risk rather than auto-demoted.
"""
import re

_BASE_CODE = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3,
              ord("a"): 0, ord("c"): 1, ord("g"): 2, ord("t"): 3}

# Ordered most-specific first so lab vectors & pathogen/niche markers beat generic IS/Tn patterns.
_SPECIES_PATTERNS = [
    (r"\bpuc\d|\bplasmid\b|\bvector\b|\bunivec\b|\bpegfp|\bplko|\blenticrispr|\bpcdna|gnl\|uv\|", "vector"),
    (r"\bmus musculus\b|\bmouse\b|\biap\b|\bmusd\b|\betn\b|\bb1[_ ]mm\b|\bb2[_ ]mm\b|\bl1md\b", "mouse"),
    (r"\brattus\b|\brat\b", "rat"),
    (r"\bsaccharomyces\b|\bschizosaccharomyces\b|\byeast\b|\bty[1-5]\b|\btf[12]\b", "yeast"),
    (r"\bmycoplasma\b", "mycoplasma"),
    (r"\bbradyrhizobium\b|\bralstonia\b|\bsphingomonas\b|\bmethylobacterium\b|\bburkholderia\b|\bcutibacterium\b|\bacinetobacter\b|\bstenotrophomonas\b|\bpseudomonas\b", "kitome_reagent"),
    (r"\bchlamydia\b|\bmycobacterium\b|\brickettsia\b|\bcoxiella\b|\blegionella\b|\blisteria\b|\bbartonella\b|\bbrucella\b|\bis6110\b", "intracellular"),
    (r"\bhelicobacter\b|\bh\.? ?pylori\b|\bbacteroides\b|\bclostridioides\b|\bclostridium\b|\blactobacillus\b|\benterococcus\b|\bakkermansia\b|\bctndot\b|\btn916\b|\btn5397\b|\btn4351\b|\bis605\b|\bis607\b|\bis608\b|\bis200\b|\bis4351\b|\btn1546\b", "mucosal_gut"),
    (r"\bstaphylococcus\b|\bs\.\s*aureus\b|\btn551\b|\btn554\b|\bis1595\b", "gram_pos"),
    (r"\bstreptococcus\b|\bprevotella\b|\bveillonella\b|\bfusobacterium\b|\bporphyromonas\b|\brothia\b|\bactinomyces\b|\bhaemophilus\b|\bneisseria\b|\btreponema\b", "oral_flora"),
    (r"\bescherichia\b|\be\.? ?coli\b|\bsalmonella\b|\bshigella\b|\bklebsiella\b|\bproteus\b|\benterobacter\b|\btn(?:3|5|7|9|10|21)\b", "enterobacterales"),
    (r"\bdrosophila\b|\bfly\b|\bmos1\b|\bminos\b|\bhobo\b|\bhermes\b|\bcopia\b|\bgypsy\b|\bp[_ ]dmel\b", "insect"),
    (r"\bcandida\b|\bmalassezia\b|\baspergillus\b|\bcryptococcus\b|\bfung\w*\b", "commensal_fungi"),
    (r"\bdemodex\b", "skin_mite"),
    (r"\bblastocystis\b|\btrichomonas\b|\bentamoeba\b|\bgiardia\b|\bschistosoma\b", "gut_parasite"),
    (r"\btoxoplasma\b|\bplasmodium\b|\bleishmania\b|\btrypanosoma\b", "intracellular_protozoa"),
    (r"\bbos taurus\b|\bsus scrofa\b|\bgallus\b|\bbovb\b|\bpre-?1\b|\bart2\b", "dietary_animal"),
    (r"\btriticum\b|\boryza\b|\bglycine\b|\bwheat\b|\brice\b|\bsoybean\b", "dietary_plant"),
    (r"\baedes\b|\banopheles\b|\bixodes\b|\bmosquito\b|\btick\b", "arthropod_vector"),
    (r"\bzea mays\b|\bmaize\b|\btobacco\b|\bbarley\b|\barabidopsis\b|\bbare-?1\b|\btnt1\b|\bhelitron\b", "plant"),
]
_COMPILED_SPECIES = [(re.compile(pat, re.IGNORECASE), sp) for pat, sp in _SPECIES_PATTERNS]

_ORAL_RE = re.compile(r"\b(?:saliva|buccal|oral|periodont\w*|gingiv\w*|plaque|tongue|pharyn\w*|tonsil)\b", re.I)
_SKIN_RE = re.compile(r"\b(?:skin|epiderm\w*|derm\w*|sebace\w*|follicl\w*|scalp)\b", re.I)
_GUT_RE = re.compile(r"\b(?:colon|colorectal|rectum|rectal|gut|intestin\w*|ileum|cecum|stool|fecal|ibd|crohn|ulcerative colitis|crc)\b", re.I)
_GASTRIC_RE = re.compile(r"\b(?:gastric|stomach|pylori|antrum|fundus|duoden\w*)\b", re.I)
_LUNG_RE = re.compile(r"\b(?:cystic fibrosis|\bcf\b|sputum|bronch\w*|airway|lung)\b", re.I)
_INTRA_RE = re.compile(r"\b(?:chlamydia|salmonella|mycobacterium|tuberculosis|rickettsia|coxiella|legionella|listeria|bartonella|brucella|intracellular)\b", re.I)
_CONTROL_RE = re.compile(r"\b(?:control_cell_line|control_primary|cell line|hela|hek293|293t|blood|pbmc|buffy|marrow)\b", re.I)

LEGACY_BACTERIA_BUCKETS = frozenset({"kitome_reagent", "intracellular", "mucosal_gut", "oral_flora", "gram_pos", "enterobacterales"})


def canonical_kmers(seq, k=25):
    """Yields canonical 2-bit k-mer integer codes over A/C/G/T (skips windows with N/IUPAC)."""
    if len(seq) < k:
        return
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = rev = run = 0
    for ch in seq.encode("ascii", "ignore"):
        code = _BASE_CODE.get(ch)
        if code is None:
            fwd = rev = run = 0
            continue
        fwd = ((fwd << 2) | code) & mask
        rev = (rev >> 2) | ((3 - code) << shift)
        run += 1
        if run >= k:
            yield fwd if fwd < rev else rev


def build_index(species_sequences, k=25, stride=1):
    """Builds {canonical_kmer: species} from {species: [seq1, seq2, ...]}.

    Drops k-mers shared by multiple species so each retained k-mer is diagnostic of one organism.
    """
    owner = {}
    for species, seqs in species_sequences.items():
        for seq in seqs:
            for idx, code in enumerate(canonical_kmers(seq, k)):
                if stride > 1 and idx % stride != 0:
                    continue
                prev = owner.get(code)
                if prev is None:
                    owner[code] = species
                elif prev != species:
                    owner[code] = ""  # ambiguous across species
    return {code: sp for code, sp in owner.items() if sp}


def scan_reads(reads, index, k=25, max_reads=50_000):
    """Screens up to `max_reads` sequences against `index`, returning per-species counts and risk level."""
    counts = {}
    checked = 0
    for seq in reads:
        if checked >= max_reads:
            break
        checked += 1
        hit_species = set()
        for code in canonical_kmers(seq, k):
            sp = index.get(code)
            if sp:
                hit_species.add(sp)
        for sp in hit_species:
            counts[sp] = counts.get(sp, 0) + 1
    report = {}
    for sp, n in sorted(counts.items(), key=lambda kv: -kv[1]):
        frac = n / checked if checked else 0.0
        risk = "high" if (frac >= 0.005 or n >= 250) else "moderate" if (frac >= 0.0005 or n >= 25) else "low"
        report[sp] = {"reads": n, "checked": checked, "fraction": round(frac, 6), "risk": risk}
    return {"checked": checked, "k": k, "species": report}


_CRAM3_EOF = bytes.fromhex(
    "0f000000ffffffff0fe0454f4600000000010005bdd94f0001000606010001000100ee63014b"
)


def _find_crai(cram_path):
    from pathlib import Path
    p = Path(cram_path)
    for cand in (Path(f"{p}.crai"), p.with_suffix(".crai")):
        if cand.is_file():
            return cand
    return None


def _parse_crai(crai_path):
    """Parses a gzipped `.crai` index into `(all_offsets, star_offsets, rid_counts)`."""
    import gzip
    from collections import Counter

    all_off = set()
    star_off = set()
    rid_counts = Counter()
    with gzip.open(str(crai_path), "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            rid = int(parts[0])
            off = int(parts[3])
            all_off.add(off)
            if rid == -1:
                star_off.add(off)
            elif rid >= 0:
                rid_counts[rid] += 1
    return sorted(all_off), sorted(star_off), rid_counts


def _pick_strided(offsets, k):
    if len(offsets) <= k:
        return list(offsets)
    if k <= 1:
        return [offsets[0]]
    return [offsets[round(i * (len(offsets) - 1) / (k - 1))] for i in range(k)]


def _iter_cram_star_containers(cram_path, reference_fasta, all_offsets, star_offsets, target_reads):
    """Reads genuinely unmapped reads from evenly strided `refId=-1` CRAM v3 containers.

    Avoids the htslib `.crai` `fetch("*")` quirk where `fetch("*")` returns only the final
    `-1` slice instead of all unmapped-unmapped containers.
    """
    import os
    import tempfile
    import pysam

    if not all_offsets or not star_offsets or target_reads <= 0:
        return
    cram_size = os.path.getsize(cram_path)
    hdr_end = all_offsets[0]
    with open(cram_path, "rb") as fh:
        hdr = fh.read(hdr_end)
        if len(hdr) < 6 or hdr[:4] != b"CRAM" or hdr[4] != 3:
            return
        fh.seek(max(0, cram_size - len(_CRAM3_EOF)))
        has_eof = fh.read(len(_CRAM3_EOF)) == _CRAM3_EOF
    body_end = cram_size - len(_CRAM3_EOF) if has_eof else cram_size
    off_idx = {off: i for i, off in enumerate(all_offsets)}

    remaining = list(star_offsets)
    yielded = 0
    k_batch = max(1, (target_reads + 7999) // 8000 + 2)
    while remaining and yielded < target_reads:
        selected = _pick_strided(remaining, min(len(remaining), k_batch))
        sel_set = set(selected)
        remaining = [o for o in remaining if o not in sel_set]
        with tempfile.TemporaryDirectory() as td:
            mini = os.path.join(td, "star.cram")
            with open(cram_path, "rb") as src, open(mini, "wb") as dst:
                dst.write(hdr)
                for off in selected:
                    idx = off_idx[off]
                    end = all_offsets[idx + 1] if idx + 1 < len(all_offsets) else body_end
                    if end > off:
                        src.seek(off)
                        dst.write(src.read(end - off))
                dst.write(_CRAM3_EOF)
            with pysam.AlignmentFile(mini, "rc", reference_filename=str(reference_fasta)) as mb:
                for rec in mb:
                    if rec.is_secondary or rec.is_supplementary or not rec.is_unmapped:
                        continue
                    seq = rec.query_sequence
                    if not seq:
                        continue
                    yield seq
                    yielded += 1
                    if yielded >= target_reads:
                        return


def scan_cram_unmapped(cram_path, index, reference_fasta=None, k=25, max_reads=50_000):
    """Streams genuinely unmapped reads (`rec.is_unmapped`) from a `.wra.cram` or BAM into `scan_reads()`.

    When indexed (`.crai`/`.bai`), samples evenly strided unmapped-unmapped (`*`) reads first
    (bypassing htslib's single-slice `.crai` `fetch("*")` quirk), then distributes the remaining
    budget across populated chromosomes (reading `.crai` `refId`s when `get_index_statistics()`
    reports zeros), before draining any leftover `*` reads.
    """
    import pysam

    is_cram = str(cram_path).lower().endswith(".cram")
    if is_cram and not reference_fasta:
        raise ValueError(f"reference_fasta is required to read CRAM archive {cram_path}")
    open_mode = "rc" if is_cram else "rb"
    open_kwargs = {"reference_filename": str(reference_fasta)} if is_cram else {}

    crai_all, crai_star, crai_rids = [], [], {}
    if is_cram:
        crai_path = _find_crai(cram_path)
        if crai_path is not None:
            try:
                crai_all, crai_star, crai_rids = _parse_crai(crai_path)
            except Exception:
                crai_all, crai_star, crai_rids = [], [], {}

    def iter_reads():
        with pysam.AlignmentFile(str(cram_path), open_mode, **open_kwargs) as bam:
            indexed = False
            try:
                indexed = bool(bam.has_index())
            except Exception:
                indexed = False
            if indexed:
                yielded = 0
                star_cap = max(1, (max_reads * 4) // 5)
                star_leftover = []
                used_crai_star = False
                if is_cram and crai_star and crai_all:
                    try:
                        for seq in _iter_cram_star_containers(
                            cram_path, reference_fasta, crai_all, crai_star, max_reads
                        ):
                            used_crai_star = True
                            if yielded < star_cap:
                                yield seq
                                yielded += 1
                            elif len(star_leftover) < (max_reads - star_cap):
                                star_leftover.append(seq)
                            else:
                                break
                    except Exception:
                        used_crai_star = False
                        star_leftover.clear()
                star_more = False
                if not used_crai_star:
                    try:
                        for rec in bam.fetch("*"):
                            if rec.is_secondary or rec.is_supplementary or not rec.is_unmapped:
                                continue
                            seq = rec.query_sequence
                            if not seq:
                                continue
                            if yielded >= star_cap:
                                star_more = True
                                break
                            yield seq
                            yielded += 1
                    except ValueError:
                        indexed = False
                if indexed:
                    rem = max_reads - yielded
                    if rem > 0:
                        refs = []
                        try:
                            stats = bam.get_index_statistics()
                            refs = [s.contig for s in stats if (s.mapped + s.unmapped) > 0]
                        except Exception:
                            refs = []
                        if not refs:
                            if crai_rids:
                                top_rids = [
                                    rid for rid, _ in crai_rids.most_common(32)
                                    if 0 <= rid < len(bam.references)
                                ]
                                top_rids.sort(key=lambda r: crai_rids[r])
                                refs = [bam.references[rid] for rid in top_rids]
                            else:
                                refs = list(bam.references)
                        if refs:
                            for idx_c, chrom in enumerate(refs):
                                if yielded >= max_reads:
                                    break
                                left_chrs = len(refs) - idx_c
                                per_chr = max(1, (max_reads - yielded + left_chrs - 1) // left_chrs)
                                taken = 0
                                try:
                                    for rec in bam.fetch(chrom):
                                        if rec.is_secondary or rec.is_supplementary or not rec.is_unmapped:
                                            continue
                                        seq = rec.query_sequence
                                        if not seq:
                                            continue
                                        yield seq
                                        yielded += 1
                                        taken += 1
                                        if taken >= per_chr or yielded >= max_reads:
                                            break
                                except ValueError:
                                    continue
                    if yielded < max_reads:
                        if star_leftover:
                            for seq in star_leftover:
                                if yielded >= max_reads:
                                    break
                                yield seq
                                yielded += 1
                        elif star_more:
                            skipped = 0
                            try:
                                for rec in bam.fetch("*"):
                                    if rec.is_secondary or rec.is_supplementary or not rec.is_unmapped:
                                        continue
                                    seq = rec.query_sequence
                                    if not seq:
                                        continue
                                    if skipped < star_cap:
                                        skipped += 1
                                        continue
                                    yield seq
                                    yielded += 1
                                    if yielded >= max_reads:
                                        break
                            except ValueError:
                                pass
                    return

            for rec in bam.fetch(until_eof=True):
                if rec.is_secondary or rec.is_supplementary or not rec.is_unmapped:
                    continue
                seq = rec.query_sequence
                if seq:
                    yield seq

    return scan_reads(iter_reads(), index, k=k, max_reads=max_reads)


def species_of_donor(donor_label, info=None):
    """Maps a donor element (label + info dict) to its sentinel organism bucket, or None."""
    info = info or {}
    if str(info.get("sub_kind") or "").strip().lower() == "lab_vector":
        return "vector"
    text = " ".join(
        str(x) for x in (donor_label, info.get("Organism", ""), info.get("Family", ""), info.get("Class", ""), info.get("Notes", ""))
        if x
    )
    for pat, sp in _COMPILED_SPECIES:
        if pat.search(text):
            return sp
    return None


def expected_flora_for_sample(sample_meta):
    """Returns the set of taxon buckets considered expected endogenous/infection flora for a sample."""
    if not sample_meta:
        return set()
    blob = " ".join(
        str(sample_meta.get(k) or "")
        for k in ("tissue", "tissue_context", "disease", "infection", "sample_title", "description")
    )
    grp = str(sample_meta.get("sample_group") or "")
    expected = set()
    if _ORAL_RE.search(blob):
        expected.update(("oral_flora", "commensal_fungi"))
    if _SKIN_RE.search(blob):
        expected.update(("commensal_fungi", "skin_mite"))
    if _GUT_RE.search(blob):
        expected.update(("mucosal_gut", "enterobacterales", "commensal_fungi", "gut_parasite"))
    if _GASTRIC_RE.search(blob):
        expected.add("mucosal_gut")
    if _LUNG_RE.search(blob):
        expected.update(("oral_flora", "kitome_reagent"))
    if _INTRA_RE.search(blob):
        expected.update(("intracellular", "enterobacterales"))
    if not expected and _CONTROL_RE.search(f"{grp} {blob}"):
        return set()
    return expected


def is_expected_flora(species, sample_meta):
    """Returns True when `species` is expected flora for the sample's tissue/infection metadata."""
    return species in expected_flora_for_sample(sample_meta)


def annotate_contamination(transfers, sample_reports, contigs, sample_meta=None):
    """Flags transfers whose sample has moderate/high bulk DNA from the donor element's source organism.

    Unexpected kitome/contaminants emit `organism_background` (which caps tier in `rank.py`);
    expected matched-tissue flora emit `flora_chimera_risk` (flag only, no automatic tier cap).
    """
    by_name = {c["name"]: c for c in contigs}
    meta_map = sample_meta or {}
    flagged = 0
    for transfer in transfers:
        contig = by_name.get(transfer.get("virus") or "")
        if not contig or contig.get("kind") == "virus":
            continue
        sp = species_of_donor(contig.get("label") or contig.get("name"), contig.get("info"))
        if not sp:
            continue
        hits = []
        for s_name in transfer.get("samples") or []:
            sp_map = (sample_reports.get(s_name) or {}).get("species", {})
            rep = sp_map.get(sp)
            if rep is None and sp in LEGACY_BACTERIA_BUCKETS:
                rep = sp_map.get("bacteria")
            if rep and rep["risk"] in ("moderate", "high"):
                role = "expected_flora" if is_expected_flora(sp, meta_map.get(s_name)) else "unexpected_kitome"
                hits.append({"sample": s_name, "species": sp, "role": role, **rep})
        if not hits:
            continue
        transfer["contamination"] = hits
        flags = transfer.setdefault("flags", [])
        unexpected = [h for h in hits if h["role"] != "expected_flora"]
        if unexpected:
            if not any(f.get("code") == "organism_background" for f in flags):
                top_hit = max(unexpected, key=lambda h: h["fraction"])
                flags.append({
                    "code": "organism_background",
                    "text": (
                        f"Bulk {sp} DNA detected in {len(unexpected)} sample(s) (up to {top_hit['reads']:,} of "
                        f"{top_hit['checked']:,} sampled background reads, {top_hit['fraction']*100:.2f}%): "
                        f"unexpected organism/kitome contamination rather than horizontal transfer."
                    ),
                })
        else:
            if not any(f.get("code") == "flora_chimera_risk" for f in flags):
                top_hit = max(hits, key=lambda h: h["fraction"])
                flags.append({
                    "code": "flora_chimera_risk",
                    "text": (
                        f"Expected {sp} sample flora detected in {len(hits)} sample(s) (up to {top_hit['reads']:,} of "
                        f"{top_hit['checked']:,} background reads, {top_hit['fraction']*100:.2f}%): "
                        f"elevated ligation-chimera risk; verify with single-molecule host-insert-host proof."
                    ),
                })
        flagged += 1
    return flagged
