"""Mechanistic fingerprinting for transposon, retrovirus, and lab-vector insertions.

Checks whether a putative insertion carries the physical molecular scars of active transposition:
  * Exact element termini (TIRs or LTR ends, not internal random breaks)
  * Family-expected target-site duplication (TSD) length (and motif when host reference sequence is supplied)
  * Lab-vector / plasmid-backbone risk (e.g., piggyBac, Tol2, Tn3/bla, Tn5/neo, Tn10/tet, UniVec)

All logic uses the standard library only so it runs both inside the engine container and on the host.
"""
import re

END_TOLERANCE = 15  # bases from an element end (or annotated LTR edge) still counted as at the terminus
MOSAIC_END_TN5 = "CTGTCTCTTATACACATCT"  # Nextera / ATAC-seq tagmentation end, 3 mismatches from wild-type Tn5 outer end

# (regex on id/label/family, profile) — ordered most-specific first
_FAMILY_PROFILES = [
    (r"\bpiggybac\b", {"family": "piggyBac", "class": "DNA transposon", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "TTAA", "vector_risk": True}),
    (r"\btol2\b", {"family": "hAT (Tol2)", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": True}),
    (r"\bfrog ?prince\b", {"family": "Tc1/mariner (FrogPrince)", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 2), "tsd_motif": "TA", "vector_risk": True}),
    (r"\bminos\b", {"family": "Tc1/mariner (Minos)", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 2), "tsd_motif": "TA", "vector_risk": True}),
    (r"\bsleeping ?beauty\b|\bmos1\b|\bmariner\b|\btc1\b|\bis630\b|\btcmar\b", {"family": "Tc1/mariner", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 2), "tsd_motif": "TA", "vector_risk": False}),
    (r"\bhermes\b|\bhobo\b|\bac\b|\bds[_ ]|\btam3\b|\bhat\b", {"family": "hAT", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bp[_ ]dmel\b|\bp element\b|\bdna/p\b", {"family": "P element", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bmudr\b|\bmutator\b|\bmule\b", {"family": "Mutator (MULE)", "class": "DNA transposon", "terminal": "TIR", "tsd": (9, 11), "tsd_motif": "", "vector_risk": False}),
    (r"\btransib\b", {"family": "Transib", "class": "DNA transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\benspm\b|\bcacta\b|\bcmc\b", {"family": "CACTA (En/Spm)", "class": "DNA transposon", "terminal": "TIR", "tsd": (3, 3), "tsd_motif": "", "vector_risk": False}),
    (r"\bpif[-_ ]?harbinger\b|\bharbinger\b", {"family": "PIF-Harbinger", "class": "DNA transposon", "terminal": "TIR", "tsd": (3, 3), "tsd_motif": "", "vector_risk": False}),
    (r"\bkolobok\b", {"family": "Kolobok", "class": "DNA transposon", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "TTAA", "vector_risk": False}),
    (r"\bmerlin\b", {"family": "Merlin", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bsola\b", {"family": "Sola", "class": "DNA transposon", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bacadem\b", {"family": "Academ", "class": "DNA transposon", "terminal": "TIR", "tsd": (3, 3), "tsd_motif": "", "vector_risk": False}),
    (r"\bis3eu\b", {"family": "IS3EU", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 2), "tsd_motif": "", "vector_risk": False}),
    (r"\bdada\b", {"family": "Dada", "class": "DNA transposon", "terminal": "TIR", "tsd": (6, 7), "tsd_motif": "", "vector_risk": False}),
    (r"\bhelitron\b", {"family": "Helitron", "class": "Helitron", "terminal": "rolling-circle", "tsd": (0, 0), "tsd_motif": "AT", "vector_risk": False}),
    (r"\btn3\b|\btn1000\b", {"family": "Tn3", "class": "bacterial transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": True}),
    (r"\btn5\b", {"family": "Tn5", "class": "bacterial transposon", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": True}),
    (r"\btn7\b", {"family": "Tn7", "class": "bacterial transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": True}),
    (r"\btn10\b", {"family": "Tn10", "class": "bacterial transposon", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": True}),
    (r"\btn903\b", {"family": "Tn903 (IS903)", "class": "bacterial transposon", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": True}),
    (r"\bis1\b", {"family": "IS1", "class": "bacterial IS", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis3\b|\bis150\b|\bis6110\b", {"family": "IS3", "class": "bacterial IS", "terminal": "TIR", "tsd": (3, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bis5\b", {"family": "IS5", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bis6\b|\bis26\b|\bis4351\b|\btn4351\b", {"family": "IS6 (IS26/IS4351)", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bis21\b", {"family": "IS21", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bis30\b", {"family": "IS30", "class": "bacterial IS", "terminal": "TIR", "tsd": (2, 3), "tsd_motif": "", "vector_risk": False}),
    (r"\bis66\b", {"family": "IS66", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bis110\b", {"family": "IS110", "class": "bacterial IS", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bis186\b", {"family": "IS4 (IS186)", "class": "bacterial IS", "terminal": "TIR", "tsd": (10, 12), "tsd_motif": "", "vector_risk": False}),
    (r"\bis605\b|\bis607\b|\bis608\b|\bcagpai\b", {"family": "IS605/IS607 (H. pylori)", "class": "bacterial IS", "terminal": "TIR", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bis200\b", {"family": "IS200/IS605", "class": "bacterial IS", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bispg\d*\b", {"family": "ISPg (P. gingivalis)", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bisfn\d*\b|\bfusobacterium\b", {"family": "Fusobacterium IS", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bisct\w*\b|\bchlamydia\b", {"family": "Chlamydia element", "class": "intracellular bacterial TE", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bris\d+\w*\b|\brickettsia\b", {"family": "Rickettsia IS", "class": "intracellular bacterial TE", "terminal": "TIR", "tsd": (4, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis256\b", {"family": "IS256", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis481\b", {"family": "IS481", "class": "bacterial IS", "terminal": "TIR", "tsd": (6, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\bis982\b", {"family": "IS982", "class": "bacterial IS", "terminal": "TIR", "tsd": (5, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis1182\b", {"family": "IS1182", "class": "bacterial IS", "terminal": "TIR", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bis1380\b", {"family": "IS1380", "class": "bacterial IS", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bis1595\b", {"family": "IS1595", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bisl3\b", {"family": "ISL3", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\btn21\b|\btn501\b|\btn551\b|\btn1546\b|\btn4401\b", {"family": "Tn3-family", "class": "bacterial transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\btn554\b", {"family": "Tn554", "class": "bacterial transposon", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\btn916\b|\btn5397\b|\bctndot\b", {"family": "conjugative transposon (ICE)", "class": "bacterial transposon", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bgroup ii intron\b|\bll\.ltrb\b|\brmint1\b", {"family": "Group II intron", "class": "bacterial retroelement", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bphage[_ ]mu\b|\bnc_000929\b", {"family": "phage Mu", "class": "transposable phage", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bphage[_ ]is[_ ]composite\b|\bprophage[_ ]is\b", {"family": "phage+IS composite", "class": "phage-IS cassette", "terminal": "TIR", "tsd": (4, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bphage[_ ]p1\b|\bnc_005856\b", {"family": "phage P1", "class": "transducing phage", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bphage[_ ]lambda\b|\bnc_001416\b", {"family": "phage lambda", "class": "transducing phage", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bphage[_ ]p22\b|\bp22\b", {"family": "phage P22", "class": "transducing phage", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bcrassphage\b|\bnc_024711\b", {"family": "crAssphage", "class": "gut bacteriophage", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bhiv-?1\b|\bk03455\b|\baf033819\b", {"family": "HIV-1", "class": "retrovirus", "terminal": "LTR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bhtlv-?1\b|\bnc_001436\b", {"family": "HTLV-1", "class": "retrovirus", "terminal": "LTR", "tsd": (6, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\biap\b|\bmusd\b|\betn\b", {"family": "ERVK-like (IAP/MusD/ETn)", "class": "LTR retrotransposon", "terminal": "LTR", "tsd": (6, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\bpuc\d|\bpegfp|\bplko|\blenticrispr|\bpbluescript|\bpcdna|\bunivec|\bvector\b|\bplasmid\b",
     {"family": "lab vector", "class": "vector", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": True}),
    (r"\bty1\b|\bty3\b|\bty4\b|\bty5\b|\btf1\b|\btf2\b|\bbare-?1\b|\btnt1\b|\btto1\b|\bcopia\b|\bgypsy\b|\bmdg1\b|\be?412\b|\b17\.6\b|\be?297\b|\broo\b|\bzam\b|\bcer1\b|\bsushi\b|\bathila\b|\bidefix\b|\blong terminal repeat\b|\bltr/",
     {"family": "LTR retrotransposon", "class": "LTR retrotransposon", "terminal": "LTR", "tsd": (4, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\br2bm\b|\br2\b", {"family": "R2 (28S rDNA)", "class": "LINE", "terminal": "polyA", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False, "target_note": "28S rDNA"}),
    (r"\bline/r1\b|\bline/r1-", {"family": "LINE (R1)", "class": "LINE", "terminal": "polyA", "tsd": (7, 20), "tsd_motif": "", "vector_risk": False}),
    (r"\bline/|\bl1\b|\bl2\b|\bcr1\b|\bjockey\b|\bi[_ ]dm\b|\bi element\b|\bbovb\b", {"family": "LINE", "class": "LINE", "terminal": "polyA", "tsd": (7, 20), "tsd_motif": "", "vector_risk": False}),
    (r"\bple/", {"family": "Penelope (PLE)", "class": "PLE retroelement", "terminal": "polyA", "tsd": (6, 12), "tsd_motif": "", "vector_risk": False}),
    (r"\bsine/|\bb1[_ ]|\bb2[_ ]|\bid[_ ]b1\b|\bsine\b", {"family": "SINE", "class": "SINE", "terminal": "polyA", "tsd": (7, 20), "tsd_motif": "", "vector_risk": False}),
    (r"\bdna/", {"family": "DNA transposon", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 10), "tsd_motif": "", "vector_risk": False}),
]
_COMPILED = [(re.compile(pattern, re.IGNORECASE), profile) for pattern, profile in _FAMILY_PROFILES]


def family_of(name, label="", info=None):
    """Returns the mechanistic profile dict for a donor sequence, or None when not a recognized TE/retrovirus/vector."""
    info = info or {}
    clean_name = re.sub(r":\d+-\d+$", "", str(name or ""))
    clean_label = re.sub(r":\d+-\d+$", "", str(label or ""))
    hay = " ".join(str(x) for x in (clean_name, clean_label, info.get("Virus", ""), info.get("Superfamily", ""), info.get("Class", ""), info.get("Description", "")) if x)
    for pattern, profile in _COMPILED:
        if pattern.search(hay):
            return dict(profile)
    return None


# Canonical LTR boundaries for retroviruses whose GFF may omit LTR records
_KNOWN_LTR_EDGES = {
    "K03455.1": (1, 634, 9086, 9719),      # HIV-1 HXB2 provirus (5' LTR 1..634, 3' LTR 9086..9719)
    "AF033819.3": (1, 180, 8632, 9181),    # HIV-1 RefSeq RNA form (R-U5 1..180, U3-R 8632..9181)
    "NC_001436.1": (1, 404, 7927, 8507),   # HTLV-1 RefSeq RNA form (R-U5 1..404, U3-R 7927..8507)
}


_PLASMID_BACKBONE_RE = re.compile(
    r"\b(?:puc\d*|pbr322|pbluescript|pcdna|pegfp|plko|lenticrispr|univec|ampr|kanr|tetr|cmr|cole1|oric|ori[_ -]?pbr|plasmid|backbone)\b",
    re.IGNORECASE,
)


def has_plasmid_backbone_markers(contig):
    """Returns True if a donor contig carries plasmid-backbone, ori, or antibiotic-resistance markers."""
    if not contig:
        return False
    info = contig.get("info") or {}
    sub = info.get("sub_kind") or ""
    if contig.get("kind") == "control" or (contig.get("kind") == "negative_control" and sub != "lab_vector"):
        return False
    if contig.get("kind") == "vector" or sub == "lab_vector":
        return True
    hay = " ".join(str(x) for x in (contig.get("name", ""), contig.get("label", ""), info.get("Description", ""), info.get("Notes", ""), info.get("Family", ""), info.get("Markers", "")) if x)
    return bool(_PLASMID_BACKBONE_RE.search(hay))


def _ltr_edges(contig):
    """Outer and inner LTR/IS/TIR/phage boundary coordinates for a donor contig."""
    length = (contig or {}).get("length") or 0
    edges = {1, length} if length else set()
    has_ltr = False
    for gene in (contig or {}).get("genes") or []:
        if gene.get("kind") in ("LTR", "IS", "TIR", "phage"):
            has_ltr = True
            for coord in (gene.get("start"), gene.get("end")):
                if isinstance(coord, int) and coord > 0:
                    edges.add(coord)
    if not has_ltr:
        name = (contig or {}).get("name") or ""
        known = _KNOWN_LTR_EDGES.get(name)
        if known and length and abs(length - known[-1]) > 50:
            known = None
        if not known and name:
            base = name.split(".", 1)[0].upper()
            for acc, coords in _KNOWN_LTR_EDGES.items():
                if acc.split(".", 1)[0].upper() == base and (not length or abs(length - coords[-1]) <= 50):
                    known = coords
                    break
        if known:
            edges.update(c for c in known if not length or c <= length)
    return sorted(edges)


def _ends_of(joins, best):
    """Best left and right resolved joins consistent in orientation and donor contig."""
    def pick(flank):
        if best and best.get("flank") == flank:
            return best
        return next((j for j in joins if j.get("flank") == flank and j.get("donor") is not None), None)

    left, right = pick("L"), pick("R")
    if left and right:
        turned = left.get("orientation") and right.get("orientation") and left["orientation"] != right["orientation"]
        apart = abs(left["recipient"] - right["recipient"]) > 500
        other = left.get("donor_chrom") and right.get("donor_chrom") and left["donor_chrom"] != right["donor_chrom"]
        if turned or apart or other:
            if (best and best.get("flank") == "L") or (not best and (left.get("fragments") or 0) >= (right.get("fragments") or 0)):
                right = None
            else:
                left = None
    return left, right


def _pos_mh(join):
    val = join.get("microhomology")
    return max(0.0, float(val)) if isinstance(val, (int, float)) and not isinstance(val, bool) else 0.0


def _near_edge(pos, edges, tol=END_TOLERANCE):
    return pos is not None and bool(edges) and any(abs(pos - e) <= tol for e in edges)


def fingerprint_transfer(transfer, contig=None, host_seq=None, tolerance=END_TOLERANCE):
    """Computes mechanistic transposition fingerprint for one transfer dict.

    `contig` is the donor contig dict ({name, label, kind, length, genes?, info?}).
    `host_seq` is an optional (seq_start_1based, uppercase_bases) tuple spanning the recipient breakpoint.
    Returns None only when no donor name is available.
    """
    donor_name = transfer.get("virus") or (transfer.get("breakpoint") or {}).get("donor_chrom") or ""
    if not donor_name and not contig:
        return None
    label = (contig or {}).get("label") or donor_name
    kind = (contig or {}).get("kind") or "donor"
    info = (contig or {}).get("info") or {}
    sub_kind = info.get("sub_kind") or ""
    is_lab_vec = kind == "vector" or sub_kind == "lab_vector"
    is_neg_ctrl = kind == "control" or (kind == "negative_control" and not is_lab_vec)
    profile = family_of(donor_name, label, info) or {
        "family": label, "class": kind, "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": is_lab_vec,
    }
    if is_neg_ctrl:
        profile = {**profile, "class": "negative control", "vector_risk": False}
    vector_risk = bool(profile.get("vector_risk") or is_lab_vec) if not is_neg_ctrl else False
    lab_tool_risk = bool(info.get("lab_tool_risk") == "true" or (profile.get("vector_risk") and kind == "foreign_euk_te"))
    notes = []
    if lab_tool_risk:
        notes.append("Common lab transposon tool (piggyBac/Tol2/SleepingBeauty/Minos): verify against lab vector carry-over.")
    elif vector_risk:
        notes.append("Known lab vector or plasmid-backbone element (engineered/carry-over risk).")
    if profile.get("family") == "Tn5":
        notes.append(f"Check adapters: Tn5 tagmentation mosaic end ({MOSAIC_END_TN5}) resembles wild-type Tn5 outer end.")
    if profile.get("target_note"):
        notes.append(f"Canonical target: {profile['target_note']}.")

    joins = transfer.get("joins") or []
    best = transfer.get("breakpoint")
    if best and best not in joins:
        joins = [best, *joins]
    left, right = _ends_of(joins, best)
    terminal = profile.get("terminal") or "none"
    has_terminal = terminal != "none"
    edges = _ltr_edges(contig) if has_terminal else []
    left_res = bool(left and left.get("donor") is not None and (left.get("split") or 0) > 0)
    right_res = bool(right and right.get("donor") is not None and (right.get("split") or 0) > 0)
    if has_terminal:
        left_at_end = _near_edge(left["donor"], edges, tolerance) if left_res else None
        right_at_end = _near_edge(right["donor"], edges, tolerance) if right_res else None
        if left_res and right_res:
            termini_ok = bool(left_at_end and right_at_end)
        elif left_res or right_res:
            termini_ok = bool(left_at_end if left_res else right_at_end)
        else:
            termini_ok = None
    else:
        left_at_end = right_at_end = termini_ok = None

    # TSD length: positive = duplicated bases between left end (inclusive) and right start (inclusive)
    observed_tsd_bp = None
    tsd_seq = ""
    tsd_match = None
    motif_match = None
    if left_res and right_res:
        observed_tsd_bp = left["recipient"] - right["recipient"] + 1
        lo, hi = profile.get("tsd") or (0, 0)
        if hi > 0:
            mh_total = _pos_mh(left) + _pos_mh(right)
            tsd_match = (observed_tsd_bp - mh_total) <= hi and observed_tsd_bp >= lo
        if host_seq and 0 < observed_tsd_bp <= 30:
            seq_start, bases = host_seq
            a = right["recipient"] - seq_start
            b = a + observed_tsd_bp
            if 0 <= a < b <= len(bases):
                tsd_seq = bases[a:b].upper()
                motif = (profile.get("tsd_motif") or "").upper()
                if motif:
                    motif_match = tsd_seq == motif
                    if motif_match:
                        notes.append(f"Observed {observed_tsd_bp} bp TSD matches expected {motif} motif.")
                    else:
                        notes.append(f"Observed {observed_tsd_bp} bp TSD ({tsd_seq}) does not match expected {motif} motif.")

    # Verdict
    if vector_risk and kind == "vector":
        verdict = "lab_vector"
    elif not (left_res or right_res):
        verdict = "unresolved"
    elif not has_terminal:
        verdict = "viral_integration" if kind == "virus" else "non_terminal"
    elif termini_ok and (tsd_match is True) and (motif_match is not False):
        verdict = "canonical_vector" if vector_risk else "canonical_transposition"
    elif termini_ok:
        verdict = "vector_terminus" if vector_risk else "terminus_matched"
    else:
        verdict = "internal_fragment"
        term_name = {"TIR": "TIR end", "LTR": "LTR end", "polyA": "5'/3' end", "rolling-circle": "5'/3' end"}.get(terminal, "terminus")
        if left_at_end is True and right_at_end is False:
            notes.append(f"Left join matches {term_name}, but right join is an internal break inside the element.")
        elif right_at_end is True and left_at_end is False:
            notes.append(f"Right join matches {term_name}, but left join is an internal break inside the element.")
        else:
            notes.append(f"Join lies inside the element rather than at its {term_name}.")

    return {
        "family": profile["family"],
        "class": profile["class"],
        "terminal": profile["terminal"],
        "expected_tsd": list(profile.get("tsd") or (0, 0)),
        "expected_motif": profile.get("tsd_motif") or "",
        "vector_risk": vector_risk,
        "lab_tool_risk": lab_tool_risk,
        "observed_tsd_bp": observed_tsd_bp,
        "tsd_seq": tsd_seq,
        "tsd_match": tsd_match,
        "motif_match": motif_match,
        "left_at_end": left_at_end,
        "right_at_end": right_at_end,
        "termini_ok": termini_ok,
        "verdict": verdict,
        "notes": notes,
    }
