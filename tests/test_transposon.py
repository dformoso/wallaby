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
