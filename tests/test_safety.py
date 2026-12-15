"""Tests for lbpscreen.safety, on a small synthetic table."""
import pandas as pd

import lbpscreen as lbp


def meta():
    return pd.DataFrame({
        "MicrobeID": ["Faecalibacterium_prausnitzii_A2_165",
                      "Salmonella_enterica_X",
                      "Staphylococcus_aureus_Y",
                      "Staphylococcus_epidermidis_Z",     # same genus, NOT blacklisted
                      "Enterococcus_faecalis_MMH594"],
        "Genus": ["Faecalibacterium", "Salmonella", "Staphylococcus",
                  "Staphylococcus", "Enterococcus"],
    })


def test_blacklist_bundled():
    bl = lbp.safety_blacklist()
    assert {"rank", "taxon", "category"}.issubset(bl.columns)
    assert "Salmonella" in set(bl["taxon"])


def test_flag_genus_and_species():
    flagged = lbp.flag_unsafe(meta()).set_index("MicrobeID")
    assert not flagged.loc["Faecalibacterium_prausnitzii_A2_165", "unsafe"]
    assert flagged.loc["Salmonella_enterica_X", "unsafe"]            # genus rule
    assert flagged.loc["Staphylococcus_aureus_Y", "unsafe"]         # species rule
    assert not flagged.loc["Staphylococcus_epidermidis_Z", "unsafe"]  # different species
    assert flagged.loc["Enterococcus_faecalis_MMH594", "unsafe"]    # pathobiont


def test_safety_filter_removes_flagged():
    passed = lbp.safety_filter(meta())
    assert set(passed["MicrobeID"]) == {
        "Faecalibacterium_prausnitzii_A2_165", "Staphylococcus_epidermidis_Z"}


def test_safety_report_counts():
    assert lbp.safety_report(meta()).sum() == 3


def test_custom_blacklist():
    bl = pd.DataFrame({"rank": ["genus"], "taxon": ["Faecalibacterium"],
                       "category": ["test"], "reason": ["demo"]})
    flagged = lbp.flag_unsafe(meta(), blacklist=bl).set_index("MicrobeID")
    assert flagged.loc["Faecalibacterium_prausnitzii_A2_165", "unsafe"]   # now flagged
    assert not flagged.loc["Salmonella_enterica_X", "unsafe"]             # not in custom bl
