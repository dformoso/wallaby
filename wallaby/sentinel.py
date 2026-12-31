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


def scan_cram_unmapped(cram_path, index, reference_fasta=None, k=25, max_reads=50_000):
    """Streams genuinely unmapped reads (`rec.is_unmapped`) from a `.wra.cram` or BAM into `scan_reads()`.

    When indexed (`.crai`/`.bai`), scans unmapped-unmapped (`*`) pairs first so `chr1` half-mapped
    anchors cannot starve the `*` tail, then distributes the remaining budget across populated
    chromosomes before draining any leftover `*` reads.
    """
    import pysam

    is_cram = str(cram_path).lower().endswith(".cram")
    if is_cram and not reference_fasta:
        raise ValueError(f"reference_fasta is required to read CRAM archive {cram_path}")
    open_mode = "rc" if is_cram else "rb"
    open_kwargs = {"reference_filename": str(reference_fasta)} if is_cram else {}

    def iter_reads():
        with pysam.AlignmentFile(str(cram_path), open_mode, **open_kwargs) as bam:
            indexed = False
            try:
                indexed = bool(bam.has_index())
            except Exception:
                indexed = False
            if indexed:
                yielded = 0
                star_cap = max(1, max_reads // 2)
                star_more = False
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
                        try:
                            stats = bam.get_index_statistics()
                            refs = [s.contig for s in stats if (s.mapped + s.unmapped) > 0]
                        except Exception:
                            refs = list(bam.references)
                        if refs:
                            per_chr = max(1, (rem + len(refs) - 1) // len(refs))
                            for chrom in refs:
                                if yielded >= max_reads:
                                    break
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
                    if star_more and yielded < max_reads:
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
