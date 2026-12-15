"""Tests for lbpscreen.shortlist: the bundled AGORA2 table + synthetic filters."""
import pandas as pd
import pytest

import lbpscreen as lbp


def test_bundled_agora2_metadata_loads():
    meta = lbp.agora2_metadata()                 # no file path needed
    assert meta.shape[0] > 7000                  # ~7302 strains
    assert "MicrobeID" in meta.columns
    assert "Escherichia_coli_Nissle_1917" in set(meta["MicrobeID"])
    assert lbp.load_metadata() is not None        # no-path load = bundled table


def test_find_column_real_names():
    meta = lbp.agora2_metadata()
    assert lbp.find_column(meta, "oxygen") == "Oxygen Requirement"
    assert lbp.find_column(meta, "genus") == "Genus"


def test_search_strains_real_file():
    hits = lbp.search_strains(lbp.agora2_metadata(), "prausnitzii")
    assert len(hits) > 0
    assert (hits["Genus"].astype(str) == "Faecalibacterium").all()


# --- synthetic table for the filter logic ---
def meta():
    return pd.DataFrame({
        "MicrobeID": ["m1", "m2", "m3", "m4", "m5"],
        "Species": ["Escherichia coli Nissle 1917", "Faecalibacterium prausnitzii",
                    "Akkermansia muciniphila", "Enterococcus faecalis",
                    "Clostridioides difficile"],
        "Genus": ["Escherichia", "Faecalibacterium", "Akkermansia",
                  "Enterococcus", "Clostridioides"],
        "Phylum": ["Proteobacteria", "Firmicutes", "Verrucomicrobia",
                   "Firmicutes", "Firmicutes"],
        "Oxygen Requirement": ["Facultative anaerobe", "Obligate anaerobe",
                               "Obligate anaerobe", "Facultative anaerobe", "Anaerobe"],
    })


def test_taxon_filter():
    assert len(lbp.taxon_filter(meta(), "phylum", ["Firmicutes"])) == 3


def test_oxygen_filter():
    assert len(lbp.oxygen_filter(meta())) == 5
    assert len(lbp.oxygen_filter(meta(), keep=["obligate"])) == 2


def test_exclude_genera():
    out = lbp.exclude_genera(meta(), ["Clostridioides", "Enterococcus"])
    assert len(out) == 3 and "Clostridioides" not in set(out["Genus"])


def test_search_strains_synthetic():
    assert len(lbp.search_strains(meta(), "nissle")) == 1


def test_taxon_counts():
    assert lbp.taxon_counts(meta(), "phylum")["Firmicutes"] == 3
