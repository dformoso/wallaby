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
    assert fp_r1["expected_tsd"] == [7, 20] and fp_r1["observed_tsd_bp"] == 10 and fp_r1["tsd_match"] is True
    assert fp_r1["left_at_end"] is False and fp_r1["right_at_end"] is False and fp_r1["termini_ok"] is False
    assert fp_r1["verdict"] == "internal_fragment"
    assert all("TIR/LTR" not in n for n in fp_r1["notes"]) and any("5'/3' end" in n for n in fp_r1["notes"])

    # L2 (tick) LINE/L2 — L at 3' end (4011/4011), R internal (3984): note distinguishes L matched vs R internal, never calls it TIR/LTR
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
    assert fp_l2["left_at_end"] is True and fp_l2["right_at_end"] is False and fp_l2["termini_ok"] is False
    assert fp_l2["observed_tsd_bp"] == 11 and fp_l2["tsd_match"] is True
    assert any("Left join matches 5'/3' end" in n and "right join is an internal break" in n for n in fp_l2["notes"])
    assert all("TIR/LTR" not in n for n in fp_l2["notes"])

    # Additional Dfam 4.0 classes recognized without matching human DNA
    assert family_of("DF1", "DF1", {"Class": "Long terminal repeat of retrovirus-like element; None."})["terminal"] == "LTR"
    assert family_of("DF2", "DF2", {"Class": "DNA/TcMar-Fot1."})["tsd"] == (2, 2)
    assert family_of("DF3", "DF3", {"Class": "DNA/PIF-Harbinger."})["tsd"] == (3, 3)
    assert family_of("DF4", "DF4", {"Class": "PLE/Chlamys."})["terminal"] == "polyA"
    assert family_of("DF5", "DF5", {"Class": "DNA/."})["terminal"] == "TIR"
    assert family_of("DF6", "DF6", {"Class": "LINE/RTE-X."})["terminal"] == "polyA"
    assert family_of("DF7", "DF7", {"Class": "Unknown/."}) is None
    assert family_of("sample_1", "human blood DNA") is None
