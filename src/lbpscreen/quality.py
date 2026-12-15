"""
lbpscreen.quality - model quality control (Week 3).

Basic GEM sanity checks before a model is trusted: size, growth, and
how many internal reactions violate mass/charge balance. AGORA2 models
carry some known imbalances (generic 'R'-group reactions), so a high
but <100% balanced fraction is normal.

Author: Francis John Raymundo
"""

import pandas as pd

__all__ = ["mass_charge_balance", "quality_report"]


def mass_charge_balance(model):
    """Internal reactions whose atoms/charge don't balance (a DataFrame)."""
    boundary = set(r.id for r in model.boundary)         # exchanges/sinks are meant to be open
    bad = []
    for r in model.reactions:
        if r.id in boundary:
            continue                                     # skip boundary reactions
        imbalance = r.check_mass_balance()               # {} if balanced
        if imbalance:
            bad.append({"reaction": r.id, "imbalance": str(imbalance)})
    return pd.DataFrame(bad)


def quality_report(models):
    """One row per model: size, growth, and % of reactions mass/charge balanced."""
    rows = []
    for name, m in models.items():
        n_unbalanced = len(mass_charge_balance(m))
        internal = len(m.reactions) - len(m.boundary)
        rows.append({
            "strain": name,
            "reactions": len(m.reactions),
            "metabolites": len(m.metabolites),
            "genes": len(m.genes),
            "growth": round(m.slim_optimize() or 0, 4),
            "unbalanced": n_unbalanced,
            "pct_balanced": round(100 * (1 - n_unbalanced / internal), 1),
        })
    return pd.DataFrame(rows).set_index("strain")
