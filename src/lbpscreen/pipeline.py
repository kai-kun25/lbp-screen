"""
lbpscreen.pipeline - assemble and save a reproducible candidate shortlist.

Author: Francis John Raymundo
"""

from pathlib import Path
import pandas as pd

from .shortlist import oxygen_filter, exclude_genera    
from .safety import safety_filter                       
from .evidence import rank_candidates                    

__all__ = ["build_shortlist", "attach_verification", "save_manifest", "load_manifest", "save_candidates"]

def build_shortlist(meta, evidence=None, keep_oxygen=("anaerobe",),
                    role_points=None, top=None, controls=None):
    """Run the full screen and return (shortlist, funnel).
    'controls' is a dict {MicrobeID: role} kept even if it was filtered out."""
    funnel = [("start", len(meta))]                     # Counts the number of strains at each step
    df = oxygen_filter(meta, keep=list(keep_oxygen))    # Keeps gut-adapted strains
    funnel.append(("oxygen", len(df)))
    df = safety_filter(df)                              # Drops pathogens/pathobionts
    funnel.append(("safety", len(df)))
    df = rank_candidates(df, evidence=evidence, role_points=role_points)  # score, drop enriched, sort
    funnel.append(("scored", len(df)))

    df = df.copy()                                        # Make a copy to work with
    df["role"] = "candidate"                              # Labels discovered candidates
    if top:                                               # Optionally keep only the best N
        df = df.head(top)
        funnel.append((f"top_{top}", len(df)))

    if controls:                                          # Add controls back with their roles
        ctrl = meta[meta["MicrobeID"].isin(controls)].copy()
        ctrl["role"] = ctrl["MicrobeID"].map(controls)    # 'positive_control' / 'negative_control'
        df = df[~df["MicrobeID"].isin(controls)]          # Prevents duplication of controls
        df = pd.concat([df, ctrl], ignore_index=True)     # Stack candidates + controls
        funnel.append(("with_controls", len(df)))

    return df.reset_index(drop=True), pd.DataFrame(funnel, columns=["step", "n_strains"])

def attach_verification(shortlist, verification):
    """Add the verify_models results (growth, reactions) onto the shortlist."""
    keep = [c for c in ["loaded", "n_reactions", "growth", "note"]      # Chooses only columns that exist
           if c in verification.columns]
    return shortlist.merge(verification[["MicrobeID"] + keep],          # Joins on MicrobeID
                          on="MicrobeID", how="left")                   # Keep every shortlist row

def save_manifest(df, path, source="VMH", version="AGORA2_v2.01"):
    """Write the screened set with provenance (source, version, date)."""
    out = df.copy()
    out["source"] = source           # Source of the models (e.g., AGORA2)
    out["version"] = version         # Version of the source
    out["date_selected"] = pd.Timestamp.today().strftime("%Y-%m-%d")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(path, index=False)
    return out

def load_manifest(path):
    """Read a manifest CSV back into a DataFrame."""
    return pd.read_csv(path)                              # one line: CSV -> table

def save_candidates(shortlist, funnel, out_dir, source="VMH", version="AGORA2_v2.01"):
    """Write the three Day-10 deliverables into `out_dir`."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)               # create candidates/ if missing
    shortlist.to_csv(out / "shortlist_v1.csv", index=False)      # the ranked list
    funnel.to_csv(out / "screening_funnel.csv", index=False)     # how it was filtered
    save_manifest(shortlist, out / "manifest.csv", source, version)  # provenance
    return out
