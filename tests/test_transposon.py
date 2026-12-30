"""Tests for wallaby.transposon mechanistic TSD and termini fingerprinting."""
from wallaby.transposon import family_of, fingerprint_transfer


def test_family_lookup():
    assert family_of("piggyBac", "piggyBac")["tsd"] == (4, 4)
    assert family_of("piggyBac", "piggyBac")["tsd_motif"] == "TTAA"
    assert family_of("Tn3", "Tn3")["vector_risk"] is True
    assert family_of("K03455.1", "HIV-1")["tsd"] == (5, 5)
    assert family_of("L09137.2", "pUC19")["vector_risk"] is True


def test_canonical_piggybac_ttaa_tsd_and_termini():
    contig = {"name": "piggyBac", "label": "piggyBac", "kind": "transposon", "length": 2472, "genes": [], "info": {}}
    # Left end ends at host 1004, right end starts at host 1001 => 4 bp overlap (TTAA)
    tr = {
        "virus": "piggyBac",
        "breakpoint": {"recipient": 1004, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "piggyBac", "split": 5},
        "joins": [
            {"recipient": 1004, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "piggyBac", "split": 5},
            {"recipient": 1001, "donor": 2472, "flank": "R", "orientation": "+", "donor_chrom": "piggyBac", "split": 4},
        ],
    }
    fp = fingerprint_transfer(tr, contig, host_seq=(995, "ACCTGTTTAACAGGA"))
    assert fp["observed_tsd_bp"] == 4
    assert fp["tsd_seq"] == "TTAA"
    assert fp["tsd_match"] is True
    assert fp["motif_match"] is True
    assert fp["termini_ok"] is True
    assert fp["verdict"] == "canonical_vector"  # piggyBac carries vector_risk=True


def test_internal_break_flagged_as_internal_fragment():
    contig = {"name": "Ty3", "label": "Ty3", "kind": "transposon", "length": 5351, "genes": [], "info": {}}
    tr = {
        "virus": "Ty3",
        "breakpoint": {"recipient": 500, "donor": 2500, "flank": "L", "orientation": "+", "donor_chrom": "Ty3", "split": 3},
        "joins": [],
    }
    fp = fingerprint_transfer(tr, contig)
    assert fp["termini_ok"] is False
    assert fp["verdict"] == "internal_fragment"


def test_hiv1_rna_form_ltr_ends_recognized():
    contig = {
        "name": "AF033819.3", "label": "HIV-1", "kind": "virus", "length": 9181,
        "genes": [{"name": "5' LTR", "start": 1, "end": 180, "kind": "LTR"}, {"name": "3' LTR", "start": 8632, "end": 9181, "kind": "LTR"}],
        "info": {},
    }
    tr = {
        "virus": "AF033819.3",
        "breakpoint": {"recipient": 5000, "donor": 8632, "flank": "L", "orientation": "+", "donor_chrom": "AF033819.3", "split": 6},
        "joins": [
            {"recipient": 5000, "donor": 8632, "flank": "L", "orientation": "+", "donor_chrom": "AF033819.3", "split": 6},
            {"recipient": 4996, "donor": 180, "flank": "R", "orientation": "+", "donor_chrom": "AF033819.3", "split": 4},
        ],
    }
    fp = fingerprint_transfer(tr, contig)
    assert fp["observed_tsd_bp"] == 5
    assert fp["tsd_match"] is True
    assert fp["termini_ok"] is True
    assert fp["verdict"] == "canonical_transposition"


def test_hiv1_k03455_and_htlv1_ltr_ends_recognized_without_gff_records():
    # Proviral HIV-1 K03455.1 (9719 bp, no GFF LTR records): joins at 1 and 635, exact 5 bp TSD (#205 pattern)
    hiv_proviral = {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719, "genes": [], "info": {}}
    tr_hiv = {
        "virus": "K03455.1",
        "breakpoint": {"recipient": 211274643, "donor": 635, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "split": 14},
        "joins": [
            {"recipient": 211274643, "donor": 635, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "split": 14},
            {"recipient": 211274647, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "K03455.1", "split": 9},
        ],
    }
    fp_hiv = fingerprint_transfer(tr_hiv, hiv_proviral)
    assert fp_hiv["left_at_end"] is True and fp_hiv["right_at_end"] is True
    assert fp_hiv["termini_ok"] is True and fp_hiv["observed_tsd_bp"] == 5 and fp_hiv["tsd_match"] is True
    assert fp_hiv["verdict"] == "canonical_transposition"
    assert fp_hiv["notes"] == []

    # RNA-form HIV-1 AF033819.3 without GFF LTR records
    hiv_rna = {"name": "AF033819.3", "label": "HIV-1", "kind": "virus", "length": 9181, "genes": [], "info": {}}
    tr_rna = {
        "virus": "AF033819.3",
        "breakpoint": {"recipient": 5000, "donor": 8632, "flank": "L", "orientation": "+", "donor_chrom": "AF033819.3", "split": 6},
        "joins": [
            {"recipient": 5000, "donor": 8632, "flank": "L", "orientation": "+", "donor_chrom": "AF033819.3", "split": 6},
            {"recipient": 4996, "donor": 180, "flank": "R", "orientation": "+", "donor_chrom": "AF033819.3", "split": 4},
        ],
    }
    assert fingerprint_transfer(tr_rna, hiv_rna)["verdict"] == "canonical_transposition"

    # RNA-form HTLV-1 NC_001436.1 (8507 bp) without GFF LTR records: joins at 403 and 7927, exact 6 bp TSD
    htlv = {"name": "NC_001436.1", "label": "HTLV-1", "kind": "virus", "length": 8507, "genes": [], "info": {}}
    tr_htlv = {
        "virus": "NC_001436.1",
        "breakpoint": {"recipient": 59023, "donor": 403, "flank": "L", "orientation": "-", "donor_chrom": "NC_001436.1", "split": 8},
        "joins": [
            {"recipient": 59023, "donor": 403, "flank": "L", "orientation": "-", "donor_chrom": "NC_001436.1", "split": 8},
            {"recipient": 59018, "donor": 7927, "flank": "R", "orientation": "-", "donor_chrom": "NC_001436.1", "split": 7},
        ],
    }
    fp_htlv = fingerprint_transfer(tr_htlv, htlv)
    assert fp_htlv["termini_ok"] is True and fp_htlv["observed_tsd_bp"] == 6 and fp_htlv["tsd_match"] is True
    assert fp_htlv["verdict"] == "canonical_transposition"

    # Microhomology-shifted HTLV-1 TSD: raw L-R+1 = 8 bp with 1 bp microhomology on each side overlaps expected 6 bp TSD
    tr_htlv_mh = {
        "virus": "NC_001436.1",
        "breakpoint": {"recipient": 121509473, "donor": 403, "flank": "L", "orientation": "-", "donor_chrom": "NC_001436.1", "split": 8, "microhomology": 1.0},
        "joins": [
            {"recipient": 121509473, "donor": 403, "flank": "L", "orientation": "-", "donor_chrom": "NC_001436.1", "split": 8, "microhomology": 1.0},
            {"recipient": 121509466, "donor": 7927, "flank": "R", "orientation": "-", "donor_chrom": "NC_001436.1", "split": 7, "microhomology": 1.0},
        ],
    }
    fp_mh = fingerprint_transfer(tr_htlv_mh, htlv)
    assert fp_mh["observed_tsd_bp"] == 8 and fp_mh["tsd_match"] is True and fp_mh["verdict"] == "canonical_transposition"


def test_non_terminal_virus_and_element_do_not_emit_tir_ltr_note():
    hadv5 = {"name": "AC_000008.1", "label": "hadv5", "kind": "virus", "length": 35938, "genes": [], "info": {}}
    tr_v = {
        "virus": "AC_000008.1",
        "breakpoint": {"recipient": 43193152, "donor": 1, "flank": "R", "orientation": "-", "donor_chrom": "AC_000008.1", "split": 9},
        "joins": [
            {"recipient": 43193152, "donor": 1, "flank": "R", "orientation": "-", "donor_chrom": "AC_000008.1", "split": 9},
            {"recipient": 43193132, "donor": 4344, "flank": "L", "orientation": "-", "donor_chrom": "AC_000008.1", "split": 8},
        ],
    }
    fp_v = fingerprint_transfer(tr_v, hadv5)
    assert fp_v["termini_ok"] is None and fp_v["left_at_end"] is None and fp_v["right_at_end"] is None
    assert fp_v["verdict"] == "viral_integration"
    assert fp_v["notes"] == []

    is110 = {"name": "IS110", "label": "IS110", "kind": "bacterial_te", "length": 1550, "genes": [], "info": {}}
    tr_is = {"virus": "IS110", "breakpoint": {"recipient": 500, "donor": 700, "flank": "L", "orientation": "+", "donor_chrom": "IS110", "split": 5}, "joins": []}
    fp_is = fingerprint_transfer(tr_is, is110)
    assert fp_is["termini_ok"] is None and fp_is["verdict"] == "non_terminal" and fp_is["notes"] == []


def test_phage_is_composite_edges_and_plasmid_backbone_markers():
    from wallaby.transposon import has_plasmid_backbone_markers

    composite = {
        "name": "Salm_phage_IS_composite",
        "label": "phage_IS_composite",
        "kind": "bacterial_te",
        "length": 12000,
        "genes": [
            {"name": "IS_L", "kind": "IS", "start": 100, "end": 900},
            {"name": "prophage", "kind": "phage", "start": 901, "end": 11000},
            {"name": "IS_R", "kind": "IS", "start": 11001, "end": 11800},
        ],
        "info": {},
    }
    tr = {
        "virus": "Salm_phage_IS_composite",
        "breakpoint": {"recipient": 5000, "donor": 100, "flank": "L", "orientation": "+", "donor_chrom": "Salm_phage_IS_composite", "split": 6},
        "joins": [
            {"recipient": 5000, "donor": 100, "flank": "L", "orientation": "+", "donor_chrom": "Salm_phage_IS_composite", "split": 6},
            {"recipient": 4996, "donor": 11800, "flank": "R", "orientation": "+", "donor_chrom": "Salm_phage_IS_composite", "split": 5},
        ],
    }
    fp = fingerprint_transfer(tr, composite)
    assert fp["termini_ok"] is True
    assert fp["observed_tsd_bp"] == 5
    assert has_plasmid_backbone_markers(composite) is False

    plasmid_phage = {"name": "phage_p1_ampR", "label": "p1_colE1_kanR", "kind": "bacterial_te", "info": {"Description": "ori ColE1 backbone"}}
    assert has_plasmid_backbone_markers(plasmid_phage) is True
    ctrl = {"name": "ctrl_Ac_plasmid", "label": "Ac", "kind": "control", "info": {}}
    assert has_plasmid_backbone_markers(ctrl) is False


def test_round3_family_of_avoids_false_te_matches():
    vec = family_of("gnl|uv|X52327.1:412-508", "pBluescript II KS(+) vector DNA")
    assert vec is not None and vec["family"] == "lab vector" and vec["vector_risk"] is True
    assert family_of("custom_412", "seq:412-508") is None
    assert family_of("HeLa_helicase", "HeLa helicase fragment") is None
    assert family_of("sample_1", "human blood DNA") is None
    assert family_of("HPV16", "HPV16", {"Description": "high risk papillomavirus"}) is None
    assert family_of("RIS1", "RIS1")["family"] == "Rickettsia IS"


def test_dfam_line_r1_l2_cr1_and_class_profiles():
    # R1 (Anopheles) LINE/R1 — previously fell through to terminal="none" / non_terminal
    r1_contig = {"name": "DF002407927", "label": "DF002407927", "kind": "foreign_euk_te", "length": 8712, "genes": [], "info": {"Class": "LINE/R1."}}
    r1_tr = {
        "virus": "DF002407927",
        "breakpoint": {"recipient": 203619666, "donor": 2939, "flank": "L", "orientation": "-", "donor_chrom": "DF002407927", "split": 81},
        "joins": [
            {"recipient": 203619666, "donor": 2939, "flank": "L", "orientation": "-", "donor_chrom": "DF002407927", "split": 81},
            {"recipient": 203619657, "donor": 2914, "flank": "R", "orientation": "-", "donor_chrom": "DF002407927", "split": 70},
        ],
    }
    fp_r1 = fingerprint_transfer(r1_tr, r1_contig)
    assert fp_r1["family"] == "LINE (R1)" and fp_r1["terminal"] == "polyA"
    assert fp_r1["expected_tsd"] == [5, 20] and fp_r1["observed_tsd_bp"] == 10 and fp_r1["tsd_match"] is True
    assert fp_r1["left_at_end"] is False and fp_r1["right_at_end"] is False and fp_r1["termini_ok"] is False
    assert fp_r1["verdict"] == "internal_fragment"
    assert all("TIR/LTR" not in n for n in fp_r1["notes"]) and any("3' poly(A)" in n for n in fp_r1["notes"])

    # L2 (tick) LINE/L2 — minus-strand 3' poly(A) end at L (4011/4011) with 5' truncation at R (3984) and 11 bp TSD (canonical TPRT)
    l2_contig = {"name": "DF007626884", "label": "DF007626884", "kind": "foreign_euk_te", "length": 4011, "genes": [], "info": {"Class": "LINE/L2."}}
    l2_tr = {
        "virus": "DF007626884",
        "breakpoint": {"recipient": 35867071, "donor": 3984, "flank": "R", "orientation": "-", "donor_chrom": "DF007626884", "split": 11},
        "joins": [
            {"recipient": 35867071, "donor": 3984, "flank": "R", "orientation": "-", "donor_chrom": "DF007626884", "split": 11},
            {"recipient": 35867081, "donor": 4011, "flank": "L", "orientation": "-", "donor_chrom": "DF007626884", "split": 9},
        ],
    }
    fp_l2 = fingerprint_transfer(l2_tr, l2_contig)
    assert fp_l2["left_at_end"] is True and fp_l2["right_at_end"] is False and fp_l2["termini_ok"] is True
    assert fp_l2["observed_tsd_bp"] == 11 and fp_l2["tsd_match"] is True and fp_l2["verdict"] == "canonical_transposition"
    assert any("3' poly(A)" in n and "5' truncation" in n for n in fp_l2["notes"])
    assert all("TIR/LTR" not in n for n in fp_l2["notes"])

    # 5' end matched but 3' poly(A) internal: partial-end note never says TIR/LTR
    l2_5p_only = {
        "virus": "DF007626884",
        "breakpoint": {"recipient": 35867081, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "DF007626884", "split": 9},
        "joins": [
            {"recipient": 35867081, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "DF007626884", "split": 9},
            {"recipient": 35867071, "donor": 2000, "flank": "R", "orientation": "+", "donor_chrom": "DF007626884", "split": 11},
        ],
    }
    fp_l2_5p = fingerprint_transfer(l2_5p_only, l2_contig)
    assert fp_l2_5p["left_at_end"] is True and fp_l2_5p["right_at_end"] is False and fp_l2_5p["termini_ok"] is False
    assert any("5' end matches element start" in n for n in fp_l2_5p["notes"]) and all("TIR/LTR" not in n for n in fp_l2_5p["notes"])

    # Additional Dfam 4.0 classes recognized without matching human DNA
    assert family_of("DF1", "DF1", {"Class": "Long terminal repeat of retrovirus-like element; None."})["terminal"] == "LTR"
    assert family_of("DF2", "DF2", {"Class": "DNA/TcMar-Fot1."})["tsd"] == (2, 2)
    assert family_of("DF3", "DF3", {"Class": "DNA/PIF-Harbinger."})["tsd"] == (2, 3)
    assert family_of("DF4", "DF4", {"Class": "PLE/Chlamys."})["terminal"] == "polyA"
    assert family_of("DF5", "DF5", {"Class": "DNA/."})["terminal"] == "TIR"
    assert family_of("DF6", "DF6", {"Class": "LINE/RTE-X."})["terminal"] == "polyA"
    assert family_of("DF7", "DF7", {"Class": "Unknown/."}) is None
    assert family_of("sample_1", "human blood DNA") is None


def test_family_of_isfinder_and_dfam_class_fallbacks():
    # info["Family"] & _-delimited ISfinder names
    assert family_of("IS1016_IS1595_IS1016", "IS1016", {"Family": "IS1595"})["family"] == "IS1595"
    assert family_of("IS1016_IS1595_IS1016", "IS1016")["family"] == "IS1595"  # works even without info
    assert family_of("IS982A_IS982_IS982", "IS982A")["tsd"] == (5, 9)
    assert family_of("IS1221B_IS3_IS150", "IS1221B")["tsd"] == (3, 4)
    assert family_of("IS4Sa_IS4_IS4Sa", "IS4Sa", {"Family": "IS4"})["tsd"] == (9, 13)
    assert family_of("IS91A_IS91_IS91", "IS91A", {"Family": "IS91"})["tsd"] == (0, 0)
    # Tn3-family natural elements do NOT inherit Tn3 lab-vector risk
    assert family_of("Tn21_el", "Tn21", {"Family": "Tn3-family (Tn21)"})["vector_risk"] is False
    assert family_of("Tn3", "Tn3")["vector_risk"] is True

    # Generic Dfam class fallbacks (and wild DNA/PiggyBac. does not get vector_risk=True)
    df_pb = family_of("DF007628387", "DF007628387", {"Class": "DNA/PiggyBac."})
    assert df_pb["tsd"] == (4, 4) and df_pb["tsd_motif"] == "TTAA" and df_pb["vector_risk"] is False
    assert family_of("DF000000121", "DF000000121", {"Class": "DNA/."})["terminal"] == "TIR"
    assert family_of("DF000001090", "DF000001090", {"Class": "DNA/hAT-Ac."})["tsd"] == (8, 8)
    assert family_of("DF000000001", "DF000000001", {"Class": "LTR/."})["terminal"] == "LTR"
    assert family_of("DF000000002", "DF000000002", {"Class": "Long terminal repeat of retrovirus-like element; None."})["terminal"] == "LTR"
    assert family_of("DF000000003", "DF000000003", {"Class": "LINE/CR1."})["terminal"] == "polyA"
    assert family_of("DF000000004", "DF000000004", {"Class": "SINE/MIR."})["terminal"] == "polyA"
    assert family_of("DF000000005", "DF000000005", {"Class": "RC/Helitron."})["tsd"] == (0, 0)
    assert family_of("DF000000006", "DF000000006", {"Class": "PLE/Naiad."})["terminal"] == "polyA"
    assert family_of("DF000001098", "DF000001098", {"Class": "Unknown/."}) is None


def test_microhomology_slack_capped_at_4bp():
    contig = {"name": "piggyBac", "label": "piggyBac", "kind": "transposon", "length": 2472, "genes": [], "info": {}}
    # 18 bp host overlap with 15 bp MH MUST NOT pass as a 4 bp piggyBac TSD (old bug!)
    tr_bad = {
        "virus": "piggyBac",
        "breakpoint": {"recipient": 1018, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "piggyBac", "split": 5, "microhomology": 8},
        "joins": [
            {"recipient": 1018, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "piggyBac", "split": 5, "microhomology": 8},
            {"recipient": 1001, "donor": 2472, "flank": "R", "orientation": "+", "donor_chrom": "piggyBac", "split": 4, "microhomology": 7},
        ],
    }
    fp_bad = fingerprint_transfer(tr_bad, contig)
    assert fp_bad["observed_tsd_bp"] == 18 and fp_bad["tsd_match"] is False and fp_bad["verdict"] != "canonical_vector"

    # 8 bp host overlap with 4 bp MH (cap = 4) -> 8 - 4 = 4 <= 4 passes; 9 bp fails
    tr_ok = {
        "virus": "piggyBac",
        "breakpoint": {"recipient": 1008, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "piggyBac", "split": 5, "microhomology": 2},
        "joins": [
            {"recipient": 1008, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "piggyBac", "split": 5, "microhomology": 2},
            {"recipient": 1001, "donor": 2472, "flank": "R", "orientation": "+", "donor_chrom": "piggyBac", "split": 4, "microhomology": 2},
        ],
    }
    assert fingerprint_transfer(tr_ok, contig)["tsd_match"] is True


def test_5prime_truncated_polya_line_and_consistent_notes():
    line = {"name": "DF_L1", "label": "DF_L1", "kind": "foreign_euk_te", "length": 6000, "genes": [], "info": {"Class": "LINE/L1."}}
    # Plus strand: 5' truncated at donor=3500 (L), 3' polyA end at donor=6000 (R), 14 bp TSD
    tr_plus = {
        "virus": "DF_L1",
        "breakpoint": {"recipient": 2014, "donor": 3500, "flank": "L", "orientation": "+", "donor_chrom": "DF_L1", "split": 5},
        "joins": [
            {"recipient": 2014, "donor": 3500, "flank": "L", "orientation": "+", "donor_chrom": "DF_L1", "split": 5},
            {"recipient": 2001, "donor": 6000, "flank": "R", "orientation": "+", "donor_chrom": "DF_L1", "split": 4},
        ],
    }
    fp_p = fingerprint_transfer(tr_plus, line)
    assert fp_p["left_at_end"] is False and fp_p["right_at_end"] is True
    assert fp_p["termini_ok"] is True and fp_p["tsd_match"] is True and fp_p["verdict"] == "canonical_transposition"
    assert all("TIR/LTR" not in n for n in fp_p["notes"])

    # Minus strand: 3' polyA end at donor=6000 (L), 5' truncated at donor=4200 (R), 12 bp TSD
    tr_minus = {
        "virus": "DF_L1",
        "breakpoint": {"recipient": 2012, "donor": 6000, "flank": "L", "orientation": "-", "donor_chrom": "DF_L1", "split": 5},
        "joins": [
            {"recipient": 2012, "donor": 6000, "flank": "L", "orientation": "-", "donor_chrom": "DF_L1", "split": 5},
            {"recipient": 2001, "donor": 4200, "flank": "R", "orientation": "-", "donor_chrom": "DF_L1", "split": 4},
        ],
    }
    fp_m = fingerprint_transfer(tr_minus, line)
    assert fp_m["termini_ok"] is True and fp_m["tsd_match"] is True and fp_m["verdict"] == "canonical_transposition"

    # Internal polyA break (neither end at 3' polyA) must NOT call it TIR/LTR
    tr_int = {
        "virus": "DF_L1",
        "breakpoint": {"recipient": 2012, "donor": 2000, "flank": "L", "orientation": "+", "donor_chrom": "DF_L1", "split": 5},
        "joins": [
            {"recipient": 2012, "donor": 2000, "flank": "L", "orientation": "+", "donor_chrom": "DF_L1", "split": 5},
            {"recipient": 2001, "donor": 4000, "flank": "R", "orientation": "+", "donor_chrom": "DF_L1", "split": 4},
        ],
    }
    fp_int = fingerprint_transfer(tr_int, line)
    assert fp_int["termini_ok"] is False and fp_int["verdict"] == "internal_fragment"
    assert any("3' poly(A)" in n for n in fp_int["notes"]) and all("TIR/LTR" not in n for n in fp_int["notes"])

    # TIR element with one end at terminus and one internal: note does not contradict left_at_end=True
    ty = {"name": "Ty3", "label": "Ty3", "kind": "transposon", "length": 5351, "genes": [], "info": {}}
    tr_one_end = {
        "virus": "Ty3",
        "breakpoint": {"recipient": 2005, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "Ty3", "split": 5},
        "joins": [
            {"recipient": 2005, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "Ty3", "split": 5},
            {"recipient": 2001, "donor": 2500, "flank": "R", "orientation": "+", "donor_chrom": "Ty3", "split": 4},
        ],
    }
    fp_oe = fingerprint_transfer(tr_one_end, ty)
    assert fp_oe["left_at_end"] is True and fp_oe["right_at_end"] is False and fp_oe["termini_ok"] is False
    assert any("One end matches the LTR terminus" in n for n in fp_oe["notes"])


def test_zero_tsd_tes_support_canonical_scar():
    for name, kind, length, info in (
        ("IS605_el", "bacterial_mge", 1800, {"Family": "IS200/IS605"}),
        ("IS1182_el", "bacterial_mge", 1600, {"Family": "IS1182"}),
        ("IS110_el", "bacterial_mge", 1550, {"Family": "IS110"}),
        ("Tn916", "bacterial_mge", 18000, {}),
        ("DF_Hel", "foreign_euk_te", 4000, {"Class": "RC/Helitron."}),
    ):
        contig = {"name": name, "label": name, "kind": kind, "length": length, "genes": [], "info": info}
        tr = {
            "virus": name,
            "breakpoint": {"recipient": 1000, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": name, "split": 5},
            "joins": [
                {"recipient": 1000, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": name, "split": 5},
                {"recipient": 1001, "donor": length, "flank": "R", "orientation": "+", "donor_chrom": name, "split": 4},
            ],
        }
        fp = fingerprint_transfer(tr, contig)
        assert fp["observed_tsd_bp"] == 0 and fp["termini_ok"] is True and fp["tsd_match"] is True and fp["verdict"] == "canonical_transposition", name
        # Large host overlap (10 bp) fails zero-TSD check
        tr_wide = {**tr, "joins": [tr["joins"][0], {**tr["joins"][1], "recipient": 991}]}
        fp_wide = fingerprint_transfer(tr_wide, contig)
        assert fp_wide["observed_tsd_bp"] == 10 and fp_wide["tsd_match"] is False, name


def test_l2_13_natural_bacterial_plasmids_not_vector_and_adapter_is_vector():
    from wallaby.transposon import has_plasmid_backbone_markers

    natural_plasmids = [
        {"name": "NC_001372.1", "label": "Chlam_pCHL1", "kind": "bacterial_mge", "length": 7502,
         "info": {"Organism": "Chlamydia trachomatis", "Family": "Chlamydia cryptic plasmid pCHL1"}},
        {"name": "AF159249.1", "label": "Fuso_pFN1", "kind": "bacterial_mge", "length": 5887,
         "info": {"Organism": "Fusobacterium nucleatum", "Family": "Fusobacterium plasmid pFN1"}},
        {"name": "NC_007110.1", "label": "Rick_pRF", "kind": "bacterial_mge", "length": 62829,
         "info": {"Organism": "Rickettsia felis", "Family": "Rickettsia conjugative plasmid pRF"}},
        {"name": "NC_004704.2", "label": "Cox_pQpH1", "kind": "bacterial_mge", "length": 37319,
         "info": {"Organism": "Coxiella burnetii", "Family": "Coxiella plasmid pQpH1"}},
    ]
    for c in natural_plasmids:
        assert has_plasmid_backbone_markers(c) is False, c["name"]
        prof = family_of(c["name"], c["label"], c["info"], kind=c["kind"])
        assert prof is not None and prof["vector_risk"] is False and prof["family"] == "natural bacterial plasmid", c["name"]
        tr = {"virus": c["name"], "breakpoint": {"recipient": 500, "donor": 1000, "flank": "L", "orientation": "+", "donor_chrom": c["name"], "split": 4}, "joins": []}
        fp = fingerprint_transfer(tr, c)
        assert fp["vector_risk"] is False and fp["verdict"] != "canonical_vector", c["name"]

    # Sequencing adapter tagged on negative_control stays recognized as vector/adapter (L2-3 Guardrail 2)
    pfos = {"name": "gnl|uv|JX069762.1:1-134", "label": "Cloning vector pFosill-2", "kind": "negative_control",
            "info": {"sub_kind": "sequencing_adapter"}}
    assert has_plasmid_backbone_markers(pfos) is True
    # Engineered lab vector with ColE1/AmpR still flagged
    eng = {"name": "pUC19_custom", "label": "pUC19", "kind": "bacterial_mge", "info": {"Description": "pUC19 cloning vector AmpR"}}
    assert has_plasmid_backbone_markers(eng) is True


def test_l8_5_known_ltr_edges_polarity_and_inward_bounds():
    hiv_p = {"name": "K03455.1", "label": "HIV-1", "kind": "virus", "length": 9719, "genes": [], "info": {}}
    # Valid provirus (tr#254 pattern): L,+,1 (U3 start) & R,+,635 (+1 past U5 end) -> canonical_transposition
    tr_ok = {
        "virus": "K03455.1",
        "breakpoint": {"recipient": 211274643, "donor": 635, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "split": 12},
        "joins": [
            {"recipient": 211274643, "donor": 635, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "split": 12},
            {"recipient": 211274647, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "K03455.1", "split": 7},
        ],
    }
    assert fingerprint_transfer(tr_ok, hiv_p)["termini_ok"] is True

    # Valid minus-strand single flank (tr#3046 pattern): R,-,1 (exiting U3 start) -> termini_ok=True
    tr_rm1 = {"virus": "K03455.1", "breakpoint": {"recipient": 1000, "donor": 1, "flank": "R", "orientation": "-", "donor_chrom": "K03455.1", "split": 4}, "joins": []}
    assert fingerprint_transfer(tr_rm1, hiv_p)["termini_ok"] is True

    # Internal PPT break upstream of 3' LTR (tr#3149 pattern: R,-,9079 is 7 bp outside U3 9086) -> rejected!
    tr_ppt = {"virus": "K03455.1", "breakpoint": {"recipient": 1000, "donor": 9079, "flank": "R", "orientation": "-", "donor_chrom": "K03455.1", "split": 2}, "joins": []}
    fp_ppt = fingerprint_transfer(tr_ppt, hiv_p)
    assert fp_ppt["termini_ok"] is False and fp_ppt["verdict"] == "internal_fragment"

    # Backwards flank/orientation polarity (L,-,1 enters U3 instead of U5; R,+,1 exits U3 instead of U5) -> rejected!
    tr_back1 = {"virus": "K03455.1", "breakpoint": {"recipient": 1000, "donor": 1, "flank": "L", "orientation": "-", "donor_chrom": "K03455.1", "split": 4}, "joins": []}
    tr_back2 = {"virus": "K03455.1", "breakpoint": {"recipient": 1000, "donor": 1, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "split": 4}, "joins": []}
    assert fingerprint_transfer(tr_back1, hiv_p)["termini_ok"] is False
    assert fingerprint_transfer(tr_back2, hiv_p)["termini_ok"] is False

    # Outward past U5 end (R,+,640 is +6 past 634, beyond +2 slack) -> rejected!
    tr_out = {"virus": "K03455.1", "breakpoint": {"recipient": 1000, "donor": 640, "flank": "R", "orientation": "+", "donor_chrom": "K03455.1", "split": 4}, "joins": []}
    assert fingerprint_transfer(tr_out, hiv_p)["termini_ok"] is False

    # RNA-form HIV-1 AF033819.3 rejects R-region coord 1 (not U3/U5) and backwards L,+,180
    hiv_rna = {"name": "AF033819.3", "label": "HIV-1", "kind": "virus", "length": 9181, "genes": [], "info": {}}
    assert fingerprint_transfer({"virus": "AF033819.3", "breakpoint": {"recipient": 1000, "donor": 1, "flank": "L", "orientation": "+", "donor_chrom": "AF033819.3", "split": 4}, "joins": []}, hiv_rna)["termini_ok"] is False
    assert fingerprint_transfer({"virus": "AF033819.3", "breakpoint": {"recipient": 1000, "donor": 180, "flank": "L", "orientation": "+", "donor_chrom": "AF033819.3", "split": 4}, "joins": []}, hiv_rna)["termini_ok"] is False

