"""Tests for lbpscreen.pipeline."""
import pandas as pd
import lbpscreen as lbp


def test_save_load_manifest(tmp_path):
    df = pd.DataFrame({"MicrobeID": ["x"], "score": [5.0]})
    lbp.save_manifest(df, tmp_path / "m.csv", source="VMH", version="AGORA2_v2.01")
    back = lbp.load_manifest(tmp_path / "m.csv")
    assert back.loc[0, "source"] == "VMH"
    assert "date_selected" in back.columns


def test_attach_verification_left_join():
    short = pd.DataFrame({"MicrobeID": ["a", "b"], "score": [7.0, 3.0]})
    verif = pd.DataFrame({"MicrobeID": ["a"], "growth": [0.5], "n_reactions": [1000]})
    out = lbp.attach_verification(short, verif).set_index("MicrobeID")
    assert out.loc["a", "growth"] == 0.5
    assert pd.isna(out.loc["b", "growth"])          # b wasn't verified -> NaN, not dropped


def test_save_candidates_writes_three_files(tmp_path):
    short = pd.DataFrame({"MicrobeID": ["a"], "score": [5.0], "role": ["candidate"]})
    funnel = pd.DataFrame({"step": ["start"], "n_strains": [1]})
    out = lbp.save_candidates(short, funnel, tmp_path / "candidates")
    names = sorted(p.name for p in out.glob("*.csv"))
    assert names == ["manifest.csv", "screening_funnel.csv", "shortlist_v1.csv"]
