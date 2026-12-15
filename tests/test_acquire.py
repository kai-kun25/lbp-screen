"""Tests for lbpscreen.acquire (no network needed)."""
import lbpscreen as lbp

IDS = ["Escherichia_coli_Nissle_1917", "Faecalibacterium_prausnitzii_A2_165"]


def test_model_filename():
    assert lbp.model_filename(IDS[0]) == "Escherichia_coli_Nissle_1917.xml"
    assert lbp.model_filename(IDS[0], "json") == "Escherichia_coli_Nissle_1917.json"


def test_find_and_check_prefix(tmp_path):
    # mimic VMH's real naming, with the _AGORA2_v2.01 suffix
    (tmp_path / "Escherichia_coli_Nissle_1917_AGORA2_v2.01.xml").write_bytes(b"<sbml/>")
    chk = lbp.check_downloads(IDS, tmp_path).set_index("MicrobeID")
    assert chk.loc[IDS[0], "present"]                                   # found despite suffix
    assert chk.loc[IDS[0], "found_file"].endswith("_AGORA2_v2.01.xml")
    assert not chk.loc[IDS[1], "present"]                               # genuinely absent
