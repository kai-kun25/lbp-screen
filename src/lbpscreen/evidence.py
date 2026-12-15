"""
lbpscreen.evidence - disease-agnostic candidate scoring.

Supply an evidence table (which genera are depleted or enriched in a disease),
and a set of weights. The same functions then score and rank candidates for any
indication.

Author: Francis John Raymundo
"""

from importlib import resources

import pandas as pd

from .shortlist import find_column

__all__ = ["example_evidence", "load_evidence", "annotate_evidence", "score_candidates", "rank_candidates"]

BUNDLED_EVIDENCE = "example_evidence.csv"

DEFAULT_WEIGHTS = {
    "depleted": 3.0,          # genus depleted in the disease -> restore it
    "enriched": -5.0,         # genus enriched in the disease -> avoid it
    "strong_evidence": 2.0,   # bonus when the association is 'strong'
}

def example_evidence(disease=None):
    """Bundled evidence tables is on Inflammatory Bowel Disease, and will be used
    for demonstration purposes only.

    disease - keep only rows for this disease
    None - returns all rows."""
    data_file = resources.files("lbpscreen").joinpath("data", BUNDLED_EVIDENCE)
    with resources.as_file(data_file) as path:
        ev = pd.read_csv(path)
    if disease is not None:
        ev = ev[ev["disease"].astype(str).str.lower() == disease.lower()]
    return ev.reset_index(drop=True)

def load_evidence(path=None, disease=None):
    """Loading of the evidence table provided by the user.

    Required columns: 'disease, 'genus', 'association' (depleted/enriched/mixed), 
    and 'evidence_strength'. 'functional_role' is optional."""
    if path is None:
        return example_evidence(disease=disease)
    ev = pd.read_csv(path)
    if disease is not None and "disease" in ev.columns:
        ev = ev[ev["disease"].astype(str).str.lower() == disease.lower()]
    return ev.reset_index(drop=True)

def annotate_evidence(meta, evidence, genus_in_evidence="Genus"):
    """Attach evidence columns to a metadata table, matched by genus.

    Uses a left join wherein every metadata row is kept, and genera absent from the
    evidence table get NaN in the new columns."""
    genus_col = find_column(meta, "genus")
    return meta.merge(evidence, how="left", left_on=genus_col, 
                      right_on=genus_in_evidence, suffixes=("","_evid"))

def score_candidates(meta, weights=None, role_points=None):
    """Score each strain from its already annotated evidence.

    weights     : points for depleted / enriched / strong_evidence.
    role_points : optional {keyword: points} scanned in 'functional_role'
                  (e.g., {'butyrate': 2.0} for IBD). Disease-specific, so the
                  user supplies it; the function stays generic.

    Returns the table with one column per component and a total 'score'."""
    w = dict(DEFAULT_WEIGHTS)
    if weights:
        w.update(weights)

    assoc = meta["association"].astype(str).str.lower()
    strong = meta["association"].notna() & \
        meta["evidence_strength"].astype(str).str.lower().eq("strong")

    out = meta.copy()
    out["s_depleted"] = (assoc == "depleted") * w["depleted"]
    out["s_enriched"] = (assoc == "enriched") * w["enriched"]
    out["s_strong"] = strong * w["strong_evidence"]
    components = ["s_depleted", "s_enriched", "s_strong"]

    # Optional; User-defined and disease-specific
    if role_points:
        role = meta["functional_role"].astype(str).str.lower()
        for keyword, points in role_points.items():
            col = "s_" + keyword
            out[col] = role.str.contains(keyword.lower(), na=False) * points
            components.append(col)

    out["score"] = out[components].sum(axis=1)    # total across components

    return out

def rank_candidates(meta, evidence=None, weights=None, role_points=None, top=None, drop_enriched=True):
    """Annotate, score, and sort strains by score, with the best listed first.
    Taxa enriched in the diseased state are dropped from the list by default.

    evidence  : an evidence table; None uses the bundled IBD examples."""
    evidence = example_evidence() if evidence is None else evidence
    scored = score_candidates(annotate_evidence(meta, evidence), 
                              weights=weights, role_points=role_points)

    # Removes enriched taxa
    if drop_enriched:
        scored = scored[scored["association"].astype(str).str.lower() != "enriched"]
    return scored.sort_values("score", ascending=False).head(top) if top \
        else scored.sort_values("score", ascending=False)
