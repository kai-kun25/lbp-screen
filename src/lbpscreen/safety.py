"""
lbpscreen.safety - taxonomy-based safety pre-filter.

Author: Francis John Raymundo
"""
from importlib import resources

import pandas as pd

from .shortlist import find_column

__all__ = ["safety_blacklist", "flag_unsafe", "safety_filter", "safety_report"]

BUNDLED_BLACKLIST = "safety_blacklist.csv"

def _name_series(meta):
    for col in ("Species", "MicrobeID", "Strain"):
        if col in meta.columns:
            return meta[col].astype(str).str.replace("_", " ").str.lower()
    raise KeyError("no Species / MicrobeID / Strain column to match on")

def safety_blacklist():
    """The bundled list of unsafe taxa (genus- and species-level)."""
    data_file = resources.files("lbpscreen").joinpath("data", BUNDLED_BLACKLIST)
    with resources.as_file(data_file) as path:
        return pd.read_csv(path)

def flag_unsafe(meta, blacklist=None):
    """Add 'unsafe' (bool) and 'unsafe_reason' columns to the metadata.

    Unsafe if the GENUS is blacklisted, or a blacklisted SPECIES name appears
    in the strain's name"""
    bl = safety_blacklist() if blacklist is None else blacklist
    genus = meta[find_column(meta, "genus")].astype(str).str.lower()
    names = _name_series(meta)

    reason = pd.Series("", index=meta.index)

    for _, r in bl[bl["rank"] == "genus"].iterrows():
        hit = genus == str(r["taxon"]).lower()
        reason = reason.mask(hit & (reason == ""),
                            f"genus {r['taxon']} ({r['category']})")

    for _, r in bl[bl["rank"] == "species"].iterrows():
        hit = names.str.contains(str(r["taxon"]).lower(), na=False)
        reason = reason.mask(hit & (reason == ""),
                            f"species {r['taxon']} ({r['category']})")

    out = meta.copy()
    out["unsafe"] = reason != ""
    out["unsafe_reason"] = reason
    return out

def safety_filter(meta, blacklist=None):
    """Returns only the strains that pass the safety pre-filter."""
    flagged = flag_unsafe(meta, blacklist=blacklist)
    return flagged[~flagged["unsafe"]]                     # ~ = keep the SAFE ones

def safety_report(meta, blacklist=None):
    """Reports how many strains each category of the blacklist removed"""
    flagged = flag_unsafe(meta, blacklist=blacklist)
    removed = flagged[flagged["unsafe"]]
    return removed["unsafe_reason"].value_counts()
