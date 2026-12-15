"""Tests for lbpscreen.evidence: disease-agnostic scoring."""
import pandas as pd

import lbpscreen as lbp


def meta():
    return pd.DataFrame({
        "MicrobeID": ["fprau", "ecoli", "akk", "unknown"],
        "Genus": ["Faecalibacterium", "Escherichia", "Akkermansia", "Zzz"],
    })


def test_example_evidence_filter_by_disease():
    ibd = lbp.example_evidence(disease="IBD")
    assert "Faecalibacterium" in set(ibd["Genus"])
    assert len(ibd) <= len(lbp.example_evidence())


def test_annotate_left_join_keeps_all():
    ann = lbp.annotate_evidence(meta(), lbp.example_evidence())
    assert len(ann) == 4
    assert pd.isna(ann.set_index("MicrobeID").loc["unknown", "association"])


def test_score_is_disease_agnostic():
    ev_a = pd.DataFrame({"Genus": ["Akkermansia"], "association": ["depleted"],
                         "evidence_strength": ["moderate"]})
    ev_b = pd.DataFrame({"Genus": ["Akkermansia"], "association": ["enriched"],
                         "evidence_strength": ["moderate"]})
    a = lbp.score_candidates(lbp.annotate_evidence(meta(), ev_a)).set_index("Genus")
    b = lbp.score_candidates(lbp.annotate_evidence(meta(), ev_b)).set_index("Genus")
    assert a.loc["Akkermansia", "score"] == 3.0     # depleted
    assert b.loc["Akkermansia", "score"] == -5.0    # enriched


def test_role_points_optional():
    ev = pd.DataFrame({"Genus": ["Faecalibacterium"], "association": ["depleted"],
                       "evidence_strength": ["strong"],
                       "functional_role": ["butyrate producer"]})
    ann = lbp.annotate_evidence(meta(), ev)
    plain = lbp.score_candidates(ann).set_index("Genus").loc["Faecalibacterium", "score"]
    withrole = lbp.score_candidates(ann, role_points={"butyrate": 2.0}
                                    ).set_index("Genus").loc["Faecalibacterium", "score"]
    assert plain == 5.0           # depleted 3 + strong 2
    assert withrole == 7.0        # + butyrate 2


def test_rank_drops_enriched():
    ranked = lbp.rank_candidates(meta())          # bundled IBD example
    assert "Escherichia" not in set(ranked["Genus"])
    assert ranked.iloc[0]["Genus"] == "Faecalibacterium"
