"""
lbpscreen.acquire - check and verify downloaded AGORA2 models.

Models are downloaded by hand from VMH. VMH names them
<MicrobeID>_AGORA2_v2.01.xml, so files are matched by MicrobeID PREFIX,
not exact name. Disease-agnostic: it only inspects files.

Author: Francis John Raymundo
"""

from pathlib import Path                         # file-path tools
import pandas as pd

from .io import read_model                       # the harmonizing loader (Week 1)

__all__ = ["model_filename", "find_model_file", "check_downloads", "verify_models"]

FORMAT_EXT = {"mat": "mat", "sbml": "xml", "xml": "xml", "json": "json"}   # format -> extension
MODEL_EXTS = {".xml", ".sbml", ".json", ".mat"}                            # recognised model files


def model_filename(microbe_id, fmt="sbml"):
    """Canonical filename for a MicrobeID, e.g. '...Nissle_1917.xml'."""
    ext = FORMAT_EXT.get(fmt.lower(), fmt.lower())   # map format -> extension
    return f"{microbe_id}.{ext}"                     # glue id + extension


def find_model_file(microbe_id, model_dir, fmt="sbml"):
    """Find a downloaded file whose name starts with the MicrobeID.

    Matches '<MicrobeID>.xml' AND '<MicrobeID>_AGORA2_v2.01.xml'.
    Returns a Path, or None if nothing matches."""
    model_dir = Path(model_dir)
    want_ext = "." + FORMAT_EXT.get(fmt.lower(), fmt.lower())   # e.g. '.xml'
    hits = []
    for p in model_dir.iterdir():                    # every item in the folder
        if not p.is_file() or p.suffix.lower() not in MODEL_EXTS:
            continue                                 # skip folders and non-model files
        if p.stem == microbe_id or p.stem.startswith(microbe_id + "_"):
            hits.append(p)                           # exact or prefix match
    preferred = [p for p in hits if p.suffix.lower() == want_ext]   # prefer the asked format
    hits = preferred or hits                         # fall back to any model file
    return min(hits, key=lambda p: len(p.name)) if hits else None   # tightest match


def check_downloads(microbe_ids, model_dir, fmt="sbml"):
    """Which models are present in `model_dir`, their real filename and size."""
    rows = []
    for m in microbe_ids:
        p = find_model_file(m, model_dir, fmt)       # resolve by prefix
        rows.append({
            "MicrobeID": m,
            "found_file": p.name if p else "",
            "present": p is not None,
            "size_mb": round(p.stat().st_size / 1e6, 3) if p else 0.0,
        })
    return pd.DataFrame(rows).sort_values("present")  # missing ones first


def verify_models(microbe_ids, model_dir, fmt="sbml"):
    """Load each present file and record reactions, growth, and any error.

    Uses read_model, so SBML / JSON / mat are all harmonized on load."""
    rows = []
    for m in microbe_ids:
        p = find_model_file(m, model_dir, fmt)       # resolve by prefix
        rec = {"MicrobeID": m, "loaded": False, "n_reactions": 0,
               "growth": 0.0, "note": ""}
        if p is None:
            rec["note"] = "file missing"
        else:
            try:                                     # catch bad/corrupt files
                model = read_model(p)                # harmonizing loader
                rec["loaded"] = True
                rec["n_reactions"] = len(model.reactions)
                rec["growth"] = round(model.slim_optimize(), 4)   # default-medium growth
            except Exception as e:
                rec["note"] = f"load failed: {type(e).__name__}"
        rows.append(rec)
    return pd.DataFrame(rows)
