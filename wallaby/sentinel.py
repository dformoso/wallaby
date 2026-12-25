"""Organism-flank contamination sentinel.

Screens unmapped or background reads against species-diagnostic marker sequences (e.g., mouse,
rat, yeast, E. coli, Mycoplasma, plasmid backbones/UniVec). Real cross-species horizontal transfer
places a foreign element inside human DNA without bulk DNA from the donor organism; contamination
shows bulk reads from the donor organism across unrelated markers.
"""
import re

_BASE_CODE = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3,
              ord("a"): 0, ord("c"): 1, ord("g"): 2, ord("t"): 3}

_SPECIES_PATTERNS = [
    (r"\bmus musculus\b|\bmouse\b|\biap\b|\bmusd\b|\betn\b|\bb1[_ ]mm\b|\bb2[_ ]mm\b|\bl1md\b", "mouse"),
    (r"\brattus\b|\brat\b", "rat"),
    (r"\bsaccharomyces\b|\bschizosaccharomyces\b|\byeast\b|\bty[1-5]\b|\btf[12]\b", "yeast"),
    (r"\bescherichia\b|\be\.? ?coli\b|\bsalmonella\b|\bshigella\b|\bproteus\b|\btn[0-9]+\b|\bis[0-9]+\b", "bacteria"),
    (r"\bmycoplasma\b", "mycoplasma"),
    (r"\bdrosophila\b|\bfly\b|\bmos1\b|\bminos\b|\bhobo\b|\bhermes\b|\bcopia\b|\bgypsy\b|\bp[_ ]dmel\b", "insect"),
    (r"\bzea mays\b|\bmaize\b|\btobacco\b|\bbarley\b|\barabidopsis\b|\bbare-?1\b|\btnt1\b|\bhelitron\b", "plant"),
    (r"\bpuc\d|\bplasmid\b|\bvector\b|\bunivec\b|\bpegfp|\bplko|\blenticrispr|\bpcdna", "vector"),
]
_COMPILED_SPECIES = [(re.compile(pat, re.IGNORECASE), sp) for pat, sp in _SPECIES_PATTERNS]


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
    """Builds {canonical_kmer: set_of_species} from {species: [seq1, seq2, ...]}.

    Drop k-mers shared by multiple species so each retained k-mer is diagnostic of one organism.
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


def species_of_donor(donor_label, info=None):
    """Maps a donor element (label + info dict) to its sentinel organism bucket, or None."""
    info = info or {}
    text = " ".join(str(x) for x in (donor_label, info.get("Organism", ""), info.get("Class", ""), info.get("Notes", "")) if x)
    for pat, sp in _COMPILED_SPECIES:
        if pat.search(text):
            return sp
    return None


def annotate_contamination(transfers, sample_reports, contigs):
    """Flags transfers whose sample has moderate/high bulk DNA from the donor element's source organism."""
    by_name = {c["name"]: c for c in contigs}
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
            rep = (sample_reports.get(s_name) or {}).get("species", {}).get(sp)
            if rep and rep["risk"] in ("moderate", "high"):
                hits.append({"sample": s_name, "species": sp, **rep})
        if hits:
            transfer["contamination"] = hits
            flags = transfer.setdefault("flags", [])
            if not any(f.get("code") == "organism_background" for f in flags):
                top_hit = max(hits, key=lambda h: h["fraction"])
                flags.append({
                    "code": "organism_background",
                    "text": (f"Bulk {sp} DNA detected in {len(hits)} sample(s) (up to {top_hit['reads']:,} of "
                             f"{top_hit['checked']:,} sampled background reads, {top_hit['fraction']*100:.2f}%): "
                             f"likely organism/vector contamination rather than horizontal transfer."),
                })
            flagged += 1
    return flagged
