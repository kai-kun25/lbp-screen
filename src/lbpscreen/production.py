"""
lbpscreen.production - single-strain functional screening

Author: Francis John Raymundo
"""

import pandas as pd
from cobra.util.solver import linear_reaction_coefficients

__all__ = ["can_produce", "production_screen", "screen_on_diet", "SCFA_TARGETS"]

# anti-inflammatory SCFAs (and lactate) -> their exchange reaction IDs
SCFA_TARGETS = {"butyrate": "EX_but_e_", "acetate": "EX_ac_e_",
                "propionate": "EX_ppa_e_", "lactate": "EX_lac_L_e_"}


def _grows(v):
    return v is not None and v > 1e-6 and v == v        # v == v is False only for NaN


def can_produce(model, exchange_id, growth_fraction=0.1):
    """Maximizes the flux out of `exchange_id` while the strain still grows.

    Holds growth at >= growth_fraction * max, then maximises the product.
    Returns the flux (0.0 if none, NaN if the strain has no such exchange)."""
    with model:
        if exchange_id not in model.reactions:
            return float("nan")
        gmax = model.slim_optimize()
        if not _grows(gmax):
            return 0.0
        bio = list(linear_reaction_coefficients(model))[0]
        bio.lower_bound = growth_fraction * gmax
        model.objective = exchange_id
        model.objective_direction = "max"
        v = model.slim_optimize()
    return round(v, 4) if _grows(v) else 0.0


def production_screen(models, targets=SCFA_TARGETS, growth_fraction=0.1):
    """Table of max production for each strain x each target, on current medium."""
    rows = []
    for name, mdl in models.items():
        rec = {"strain": name, "growth": round(mdl.slim_optimize() or 0, 4)}
        for label, ex in targets.items():
            rec[label] = can_produce(mdl, ex, growth_fraction)
        rows.append(rec)
    return pd.DataFrame(rows).set_index("strain")


def screen_on_diet(models, diet, targets=SCFA_TARGETS, supplement=None,
                   growth_fraction=0.1, anaerobic=True):
    """Apply a gut diet to each strain, then screen production under it."""
    from .media import apply_gut_medium, ESSENTIAL_NUTRIENTS   # lazy import avoids cycles
    supp = ESSENTIAL_NUTRIENTS if supplement is None else supplement
    rows = []
    for name, mdl in models.items():
        with mdl:                                        # diet applied temporarily
            apply_gut_medium(mdl, diet, supplement=supp, anaerobic=anaerobic)
            rec = {"strain": name, "growth": round(mdl.slim_optimize() or 0, 4)}
            for label, ex in targets.items():
                rec[label] = can_produce(mdl, ex, growth_fraction)
        rows.append(rec)
    return pd.DataFrame(rows).set_index("strain")
