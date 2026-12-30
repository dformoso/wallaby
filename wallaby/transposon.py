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
    (r"\bsleeping ?beauty\b|\bmos1\b|\bmariner\b|\btc1\b", {"family": "Tc1/mariner", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 2), "tsd_motif": "TA", "vector_risk": False}),
    (r"\bis630\b", {"family": "IS630", "class": "bacterial IS", "terminal": "TIR", "tsd": (2, 2), "tsd_motif": "TA", "vector_risk": False}),
    (r"\bhermes\b|\bhobo\b|\bac\b|\bds[_ ]|\btam3\b|\bhat\b", {"family": "hAT", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bp[_ ]dmel\b|\bp element\b", {"family": "P element", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bmudr\b|\bmutator\b", {"family": "Mutator (MULE)", "class": "DNA transposon", "terminal": "TIR", "tsd": (9, 11), "tsd_motif": "", "vector_risk": False}),
    (r"\benspm\b|\bcacta\b", {"family": "CACTA (En/Spm)", "class": "DNA transposon", "terminal": "TIR", "tsd": (3, 3), "tsd_motif": "", "vector_risk": False}),
    (r"\bhelitron\b", {"family": "Helitron", "class": "Helitron", "terminal": "rolling-circle", "tsd": (0, 0), "tsd_motif": "AT", "vector_risk": False}),
    (r"\btn21\b|\btn501\b|\btn551\b|\btn1546\b|\btn4401\b|\btn3-family\b", {"family": "Tn3-family", "class": "bacterial transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bcrispr-associated transposon\b", {"family": "Tn7-like CAST", "class": "bacterial transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\btn3\b|\btn1000\b", {"family": "Tn3", "class": "bacterial transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": True}),
    (r"\btn5\b", {"family": "Tn5", "class": "bacterial transposon", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": True}),
    (r"\btn7\b", {"family": "Tn7", "class": "bacterial transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": True}),
    (r"\btn10\b", {"family": "Tn10", "class": "bacterial transposon", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": True}),
    (r"\btn903\b", {"family": "Tn903 (IS903)", "class": "bacterial transposon", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": True}),
    (r"\bis1\b", {"family": "IS1", "class": "bacterial IS", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis3\b|\bis150\b|\bis6110\b", {"family": "IS3", "class": "bacterial IS", "terminal": "TIR", "tsd": (3, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bis186\b", {"family": "IS4 (IS186)", "class": "bacterial IS", "terminal": "TIR", "tsd": (10, 12), "tsd_motif": "", "vector_risk": False}),
    (r"\bis4\b", {"family": "IS4", "class": "bacterial IS", "terminal": "TIR", "tsd": (9, 13), "tsd_motif": "", "vector_risk": False}),
    (r"\bis5\b", {"family": "IS5", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bis6\b|\bis26\b|\bis4351\b|\btn4351\b", {"family": "IS6 (IS26/IS4351)", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bis21\b", {"family": "IS21", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bis30\b", {"family": "IS30", "class": "bacterial IS", "terminal": "TIR", "tsd": (2, 3), "tsd_motif": "", "vector_risk": False}),
    (r"\bis66\b", {"family": "IS66", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bis91\b", {"family": "IS91", "class": "bacterial IS", "terminal": "rolling-circle", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bis110\b", {"family": "IS110", "class": "bacterial IS", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bis605\b|\bis607\b|\bis608\b|\bcagpai\b", {"family": "IS605/IS607 (H. pylori)", "class": "bacterial IS", "terminal": "TIR", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bis200\b", {"family": "IS200/IS605", "class": "bacterial IS", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bispg\d*\b", {"family": "ISPg (P. gingivalis)", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bisfn\d*\b|\bfusobacterium\b", {"family": "Fusobacterium IS", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bisct\w*\b|\bchlamydia\b", {"family": "Chlamydia element", "class": "intracellular bacterial TE", "terminal": "TIR", "tsd": (4, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bris\d+\w*\b|\brickettsia\b", {"family": "Rickettsia IS", "class": "intracellular bacterial TE", "terminal": "TIR", "tsd": (4, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis256\b", {"family": "IS256", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis481\b", {"family": "IS481", "class": "bacterial IS", "terminal": "TIR", "tsd": (6, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\bis701\b", {"family": "IS701", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bis982\b", {"family": "IS982", "class": "bacterial IS", "terminal": "TIR", "tsd": (5, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bis1182\b", {"family": "IS1182", "class": "bacterial IS", "terminal": "TIR", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bis1380\b", {"family": "IS1380", "class": "bacterial IS", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bis1595\b", {"family": "IS1595", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bis1634\b", {"family": "IS1634", "class": "bacterial IS", "terminal": "TIR", "tsd": (5, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\bisas1\b", {"family": "ISAs1", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 10), "tsd_motif": "", "vector_risk": False}),
    (r"\bisazo13\b", {"family": "ISAzo13", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bish3\b", {"family": "ISH3", "class": "bacterial IS", "terminal": "TIR", "tsd": (4, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bish6\b", {"family": "ISH6", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\biskra4\b", {"family": "ISKra4", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bisl3\b", {"family": "ISL3", "class": "bacterial IS", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bislre2\b", {"family": "ISLre2", "class": "bacterial IS", "terminal": "TIR", "tsd": (9, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bisncy\b", {"family": "ISNCY", "class": "bacterial IS", "terminal": "TIR", "tsd": (2, 10), "tsd_motif": "", "vector_risk": False}),
    (r"\btn554\b", {"family": "Tn554", "class": "bacterial transposon", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\btn916\b|\btn5397\b|\bctndot\b|\bctn341\b|\bicesde\w*\b|\bicekp\w*\b|\bsxt ice\b|\bconjugative transposon\b", {"family": "conjugative transposon (ICE)", "class": "bacterial transposon", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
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
    (r"\bpuc\d|\bpegfp|\bplko|\blenticrispr|\bpbluescript|\bpcdna|\bunivec|\bvector\b",
     {"family": "lab vector", "class": "vector", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": True}),
    (r"\bty1\b|\bty3\b|\bty4\b|\bty5\b|\btf1\b|\btf2\b|\bbare-?1\b|\btnt1\b|\btto1\b|\bcopia\b|\bgypsy\b|\bmdg1\b|\be?412\b|\b17\.6\b|\be?297\b|\broo\b|\bzam\b|\bcer1\b|\bsushi\b|\bathila\b|\bidefix\b",
     {"family": "LTR retrotransposon", "class": "LTR retrotransposon", "terminal": "LTR", "tsd": (4, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\br2bm\b|\br2\b", {"family": "R2 (28S rDNA)", "class": "LINE", "terminal": "polyA", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False, "target_note": "28S rDNA"}),
    (r"\bl1\b|\bl2\b|\bcr1\b|\bjockey\b|\bi[_ ]dm\b|\bi element\b|\bbovb\b", {"family": "LINE", "class": "LINE", "terminal": "polyA", "tsd": (7, 20), "tsd_motif": "", "vector_risk": False}),
    (r"\bb1[_ ]|\bb2[_ ]|\bid[_ ]b1\b|\bsine\b", {"family": "SINE", "class": "SINE", "terminal": "polyA", "tsd": (7, 20), "tsd_motif": "", "vector_risk": False}),
]
_COMPILED = [(re.compile(pattern, re.IGNORECASE), profile) for pattern, profile in _FAMILY_PROFILES]

# Generic Dfam / RepBase class fallbacks (evaluated on info["Class"] / info["Family"] / name after specific profiles)
_CLASS_FALLBACKS = [
    (r"\bDNA/PiggyBac\b", {"family": "piggyBac-like", "class": "DNA transposon", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "TTAA", "vector_risk": False}),
    (r"\bDNA/TcMar\b", {"family": "Tc1/mariner", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 2), "tsd_motif": "TA", "vector_risk": False}),
    (r"\bDNA/hAT\b", {"family": "hAT", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/P(?:[.\-\s]|$)", {"family": "P element", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 8), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/PIF\b", {"family": "PIF/Harbinger", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 3), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/CMC-Transib\b", {"family": "CMC-Transib", "class": "DNA transposon", "terminal": "TIR", "tsd": (5, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/CMC\b", {"family": "CACTA (CMC)", "class": "DNA transposon", "terminal": "TIR", "tsd": (3, 5), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/MULE\b", {"family": "Mutator (MULE)", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 11), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/Merlin\b", {"family": "Merlin", "class": "DNA transposon", "terminal": "TIR", "tsd": (8, 9), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/Academ\b", {"family": "Academ", "class": "DNA transposon", "terminal": "TIR", "tsd": (3, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/Kolobok\b", {"family": "Kolobok", "class": "DNA transposon", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/Sola\b", {"family": "Sola", "class": "DNA transposon", "terminal": "TIR", "tsd": (4, 4), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/Maverick\b", {"family": "Maverick/Polinton", "class": "DNA transposon", "terminal": "TIR", "tsd": (6, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/Crypton\b", {"family": "Crypton", "class": "DNA transposon", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}),
    (r"\bDNA/|\bDNA transposon\b", {"family": "DNA transposon", "class": "DNA transposon", "terminal": "TIR", "tsd": (2, 11), "tsd_motif": "", "vector_risk": False}),
    (r"\bRC/Helitron\b|\bHelitron\b", {"family": "Helitron", "class": "Helitron", "terminal": "rolling-circle", "tsd": (0, 0), "tsd_motif": "AT", "vector_risk": False}),
    (r"\bLTR/|\bLTR retrotransposon\b|\bLong terminal repeat of retrovirus-like element\b", {"family": "LTR retrotransposon", "class": "LTR retrotransposon", "terminal": "LTR", "tsd": (4, 6), "tsd_motif": "", "vector_risk": False}),
    (r"\bLINE/R2\b", {"family": "R2 (28S rDNA)", "class": "LINE", "terminal": "polyA", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False, "target_note": "28S rDNA"}),
    (r"\bLINE/R1\b", {"family": "LINE (R1)", "class": "LINE", "terminal": "polyA", "tsd": (5, 20), "tsd_motif": "", "vector_risk": False}),
    (r"\bLINE/|\bLINE\b", {"family": "LINE", "class": "LINE", "terminal": "polyA", "tsd": (5, 20), "tsd_motif": "", "vector_risk": False}),
    (r"\bSINE/|\bSINE\b", {"family": "SINE", "class": "SINE", "terminal": "polyA", "tsd": (5, 20), "tsd_motif": "", "vector_risk": False}),
    (r"\bPLE/", {"family": "Penelope (PLE)", "class": "PLE", "terminal": "polyA", "tsd": (5, 13), "tsd_motif": "", "vector_risk": False}),
    (r"\bRetroposon/", {"family": "Retroposon", "class": "Retroposon", "terminal": "polyA", "tsd": (5, 20), "tsd_motif": "", "vector_risk": False}),
]
_COMPILED_CLASSES = [(re.compile(pattern, re.IGNORECASE), profile) for pattern, profile in _CLASS_FALLBACKS]
_MGE_UNDERSCORE_TOKEN_RE = re.compile(r"^(?:IS[A-Za-z0-9]+|Tn\d+|CTn[A-Za-z0-9]+|ICE[A-Za-z0-9]+)$", re.IGNORECASE)
_NON_TE_CLASSES = frozenset({"virus", "vector", "negative control", "transducing phage", "gut bacteriophage"})
_VIRUS_ALLOWED_CLASSES = frozenset({"retrovirus", "transposable phage", "phage-IS cassette", "transducing phage", "gut bacteriophage", "vector"})


def _mge_tokens(text):
    """Extracts _-delimited ISfinder/Tn family tokens (e.g. IS1595 from IS1016_IS1595_IS1016) without splitting arbitrary names."""
    if not text or "_" not in text:
        return ""
    found = [tok for part in re.split(r"[\s|/#]+", text) for tok in part.split("_") if _MGE_UNDERSCORE_TOKEN_RE.match(tok)]
    return " ".join(found)


_NATURAL_PLASMID_PROFILE = {"family": "natural bacterial plasmid", "class": "bacterial plasmid", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": False}
_LAB_PLASMID_PROFILE = {"family": "lab vector", "class": "vector", "terminal": "none", "tsd": (0, 0), "tsd_motif": "", "vector_risk": True}
_PLASMID_WORD_RE = re.compile(r"\bplasmid\b", re.IGNORECASE)
_MGE_ELEMENT_NAME_RE = re.compile(r"\b(?:is[a-z]*\d+|tn\d+|transposon)\b", re.IGNORECASE)


def family_of(name, label="", info=None, kind=""):
    """Returns the mechanistic profile dict for a donor sequence, or None when not a recognized TE/retrovirus/vector."""
    info = info or {}
    clean_name = re.sub(r":\d+-\d+$", "", str(name or ""))
    clean_label = re.sub(r":\d+-\d+$", "", str(label or ""))
    cls_str = str(info.get("Class", "") or "")
    # Primary search on name, label, Virus, Superfamily, Family, Group, Description + IS/Tn _-delimited tokens
    # (keeps Dfam Class="DNA/PiggyBac." on DF* entries from triggering lab-tool vector_risk=True).
    mge_toks = _mge_tokens(f"{clean_name} {clean_label}")
    hay = " ".join(str(x) for x in (
        clean_name, clean_label, mge_toks,
        info.get("Virus", ""), info.get("Superfamily", ""), info.get("Family", ""), info.get("Group", ""),
        info.get("Description", ""),
    ) if x)
    # Curated natural pathogenic bacterial plasmids (e.g. Chlam_pCHL1, Fuso_pFN1, Rick_pRF, Cox_pQpH1)
    # without engineered vector/ori/resistance markers stay non-vector.
    if (
        kind in ("bacterial_mge", "bacterial_te")
        and _PLASMID_WORD_RE.search(hay)
        and not _PLASMID_BACKBONE_RE.search(hay)
        and not _MGE_ELEMENT_NAME_RE.search(f"{clean_name} {clean_label}")
    ):
        return dict(_NATURAL_PLASMID_PROFILE)
    for pattern, profile in _COMPILED:
        if kind == "virus" and profile.get("class") not in _VIRUS_ALLOWED_CLASSES:
            continue
        if pattern.search(hay):
            return dict(profile)
    # Generic Dfam / RepBase class fallbacks (Class, Family, Superfamily, clean_name)
    if kind != "virus":
        class_hay = " ".join(str(x) for x in (cls_str, info.get("Family", ""), info.get("Superfamily", ""), clean_name) if x)
        if class_hay:
            for pattern, profile in _COMPILED_CLASSES:
                if pattern.search(class_hay):
                    return dict(profile)
        if cls_str:
            for pattern, profile in _COMPILED:
                if pattern.search(cls_str):
                    return dict(profile)
    if _PLASMID_WORD_RE.search(hay):
        return dict(_NATURAL_PLASMID_PROFILE if kind in ("bacterial_mge", "bacterial_te") else _LAB_PLASMID_PROFILE)
    return None


# Canonical LTR boundaries (U3 5' proviral start, U5 3' proviral end, genome length) for retroviruses
_KNOWN_LTR_EDGES = {
    "K03455.1": {"u3": (1, 9086), "u5": (634, 9719), "len": 9719},      # HIV-1 HXB2 provirus (5' LTR 1..634, 3' LTR 9086..9719)
    "AF033819.3": {"u3": (8632,), "u5": (180,), "len": 9181},           # HIV-1 RefSeq RNA form (R-U5 1..180, U3-R 8632..9181)
    "NC_001436.1": {"u3": (7927,), "u5": (404,), "len": 8507},          # HTLV-1 RefSeq RNA form (R-U5 1..404, U3-R 7927..8507)
}


def _known_ltr_spec(contig):
    name = (contig or {}).get("name") or ""
    if not name:
        return None
    length = (contig or {}).get("length") or 0
    spec = _KNOWN_LTR_EDGES.get(name)
    if spec and length and abs(length - spec["len"]) > 50:
        spec = None
    if not spec:
        base = name.split(".", 1)[0].upper()
        for acc, entry in _KNOWN_LTR_EDGES.items():
            if acc.split(".", 1)[0].upper() == base and (not length or abs(length - entry["len"]) <= 50):
                spec = entry
                break
    return spec


_PLASMID_BACKBONE_RE = re.compile(
    r"\b(?:puc\d*|pbr322|pbluescript|pcdna|pegfp|plko|lenticrispr|univec|ampr|kanr|tetr|cmr|cole1|oric|ori[_ -]?pbr|cloning vector|expression vector|backbone)\b",
    re.IGNORECASE,
)


def has_plasmid_backbone_markers(contig):
    """Returns True if a donor contig carries engineered plasmid-backbone, ori, or antibiotic-resistance markers."""
    if not contig:
        return False
    info = contig.get("info") or {}
    sub = info.get("sub_kind") or ""
    is_vec_sub = sub in ("lab_vector", "sequencing_adapter")
    if contig.get("kind") == "control" or (contig.get("kind") == "negative_control" and not is_vec_sub):
        return False
    if contig.get("kind") == "vector" or is_vec_sub:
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
        spec = _known_ltr_spec(contig)
        if spec:
            coords = (*spec["u3"], *spec["u5"])
            edges.update(c for c in coords if not length or c <= length)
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


MH_SLACK_CAP = 4.0  # maximum microhomology slack (bp) allowed when matching observed TSD length against family range


def _pos_mh(join):
    val = join.get("microhomology")
    return max(0.0, float(val)) if isinstance(val, (int, float)) and not isinstance(val, bool) else 0.0


def _near_edge(pos, edges, tol=END_TOLERANCE):
    return pos is not None and bool(edges) and any(abs(pos - e) <= tol for e in edges)


def _join_near_known_ltr(join, spec, tol=END_TOLERANCE, out_slack=2):
    """Polarity-aware, inward-only LTR boundary match for known retroviruses.

    Integrase cleaves at U3 5' start (inward [e - out_slack, e + tol]) and U5 3' end
    (inward [e - tol, e + out_slack]):
      - (L, +) or (R, -) must hit a U3 start edge
      - (R, +) or (L, -) must hit a U5 end edge
    """
    pos = join.get("donor") if join else None
    if pos is None or not spec:
        return False
    flank, ori = join.get("flank"), join.get("orientation")
    u3, u5 = spec["u3"], spec["u5"]
    if (flank == "L" and ori == "+") or (flank == "R" and ori == "-"):
        return any(e - out_slack <= pos <= e + tol for e in u3)
    if (flank == "R" and ori == "+") or (flank == "L" and ori == "-"):
        return any(e - tol <= pos <= e + out_slack for e in u5)
    return any(e - out_slack <= pos <= e + tol for e in u3) or any(e - tol <= pos <= e + out_slack for e in u5)


def _terminal_word(terminal):
    if terminal == "TIR":
        return "TIR"
    if terminal == "LTR":
        return "LTR"
    if terminal == "polyA":
        return "3' poly(A)"
    return "element"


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
    is_lab_vec = kind == "vector" or sub_kind in ("lab_vector", "sequencing_adapter")
    is_neg_ctrl = kind == "control" or (kind == "negative_control" and not is_lab_vec)
    matched_profile = family_of(donor_name, label, info, kind=kind)
    profile = matched_profile or {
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
    lo, hi = profile.get("tsd") or (0, 0)
    is_zero_tsd_te = bool(
        matched_profile
        and (lo, hi) == (0, 0)
        and matched_profile.get("class") not in _NON_TE_CLASSES
        and not is_lab_vec
        and not is_neg_ctrl
    )
    length = (contig or {}).get("length") or 0
    edges = _ltr_edges(contig) if (has_terminal or is_zero_tsd_te) else []
    ltr_spec = _known_ltr_spec(contig) if terminal == "LTR" else None
    left_res = bool(left and left.get("donor") is not None and (left.get("split") or 0) > 0)
    right_res = bool(right and right.get("donor") is not None and (right.get("split") or 0) > 0)
    five_prime_truncated = False
    if has_terminal:
        if ltr_spec:
            left_at_end = _join_near_known_ltr(left, ltr_spec, tolerance) if left_res else None
            right_at_end = _join_near_known_ltr(right, ltr_spec, tolerance) if right_res else None
        else:
            left_at_end = _near_edge(left["donor"], edges, tolerance) if left_res else None
            right_at_end = _near_edge(right["donor"], edges, tolerance) if right_res else None
        if left_res and right_res:
            if terminal == "polyA":
                ori = left.get("orientation") or right.get("orientation")
                three_prime_ok = bool(
                    length > 0 and (
                        (ori == "+" and abs(right["donor"] - length) <= tolerance)
                        or (ori == "-" and abs(left["donor"] - length) <= tolerance)
                        or (ori is None and (abs(left["donor"] - length) <= tolerance or abs(right["donor"] - length) <= tolerance))
                    )
                )
                termini_ok = bool((left_at_end and right_at_end) or three_prime_ok)
                five_prime_truncated = bool(termini_ok and not (left_at_end and right_at_end))
                if five_prime_truncated:
                    notes.append("3' poly(A) terminus matched with 5' truncation (typical TPRT LINE/SINE integration).")
            else:
                termini_ok = bool(left_at_end and right_at_end)
        elif left_res or right_res:
            termini_ok = bool(left_at_end if left_res else right_at_end)
        else:
            termini_ok = None
    elif is_zero_tsd_te and left_res and right_res:
        l_outer = _near_edge(left["donor"], edges, tolerance)
        r_outer = _near_edge(right["donor"], edges, tolerance)
        if l_outer and r_outer:
            left_at_end = True
            right_at_end = True
            termini_ok = True
        else:
            left_at_end = right_at_end = termini_ok = None
    else:
        left_at_end = right_at_end = termini_ok = None

    # TSD length: positive = duplicated bases between left end (inclusive) and right start (inclusive)
    observed_tsd_bp = None
    tsd_seq = ""
    tsd_match = None
    motif_match = None
    if left_res and right_res:
        observed_tsd_bp = left["recipient"] - right["recipient"] + 1
        if hi > 0:
            mh_slack = min(_pos_mh(left) + _pos_mh(right), MH_SLACK_CAP)
            tsd_match = (observed_tsd_bp - mh_slack) <= hi and observed_tsd_bp >= lo
        elif is_zero_tsd_te and termini_ok is True:
            tsd_match = abs(observed_tsd_bp) <= 2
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
    elif not has_terminal and termini_ok is not True:
        verdict = "viral_integration" if kind == "virus" else "non_terminal"
    elif termini_ok and (tsd_match is True) and (motif_match is not False):
        verdict = "canonical_vector" if vector_risk else "canonical_transposition"
    elif termini_ok:
        verdict = "vector_terminus" if vector_risk else "terminus_matched"
    else:
        verdict = "internal_fragment"
        term_word = _terminal_word(terminal)
        if left_res and right_res and (bool(left_at_end) != bool(right_at_end)):
            if terminal == "polyA":
                notes.append("5' end matches element start, while the 3' poly(A) join lies inside the element.")
            else:
                notes.append(f"One end matches the {term_word} terminus, while the other join lies inside the element.")
        else:
            notes.append(f"Join lies inside the element rather than at its {term_word} terminus.")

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
