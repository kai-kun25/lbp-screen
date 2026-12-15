"""
lbpscreen.shortlist - choosing candidate strains from AGORA2 metadata.

AGORA2 ships a reconstruction info file: one row per strain , with taxonomy,
oxygen requirement, Gram stain, and more. This module filters that table down
to candidate live-biotherapeutic strains.

Author: Francis John Raymundo
"""

from importlib import resources
from pathlib import Path

import pandas as pd

__all__ = ["agora2_metadata", "load_metadata", "find_column", "taxon_filter", "oxygen_filter", "exclude_genera",
           "search_strains", "taxon_counts"]

BUNDLED_METADATA = "agora2_metadata.csv.gz"     # AGORA2 information file (7,302 models/strains)

NAME_COLUMNS = ("MicrobeID", "Species", "Strain", "Organism")

def agora2_metadata():
    """
    The full AGORA2 reconstruction info file, bundled with the package.

    Read from inside the installed package with importlib.resources, so it works wherever
    lbpscreen is installed, with no file on the user's disk. It returns one row per AGORA2
    strain (~7,302), 42 columns. The 'MicrobeID' column is the AGORA2 model filename, used
    to fetch models.
    """
    data_file = resources.files("lbpscreen").joinpath("data", BUNDLED_METADATA)
    with resources.as_file(data_file) as path:
        return pd.read_csv(path, compression="gzip")

def load_metadata(path=None, sheet=0):     # Default is AGORA2 metadata when no external file was given
    """Read a metadata table into a DataFrame."""
    if path is None:
        return agora2_metadata()
    path = Path(path)
    if path.suffix.lower() in (".xlsx", ".xls"):        # For external Excel file
        return pd.read_excel(path, sheet_name=sheet)
    return pd.read_csv(path)

def find_column(meta, *keywords):
    """First column whose name contains ALL keywords (case-insensitive).

    AGORA2 names vary ('Oxygenstat', Oxygen Requirement', ...), so
    we match by keyword instead of an exact name. Raises if none match."""
    kws = [k.lower() for k in keywords]
    for col in meta.columns:
        name = str(col).lower()
        if all(k in name for k in kws):
            return col
    raise KeyError(f"no column matching {keywords}; columns are {list(meta.columns)}")

def taxon_filter(meta, rank, values):
    """Keep rows whose taxonomic rank (e.g., 'genus', 'family', 'phylum')
    is one of values. Matching is case-insensitive."""
    col = find_column(meta, rank)                            # Finds the column containing the keyword
    wanted = {str(v).lower() for v in values}                
    keep = meta[col].astype(str).str.lower().isin(wanted)    # Searches each row for a classification on a column 
    return meta[keep]

def oxygen_filter(meta, keep=("anaerobe",)):   # Default is anaerobes (obligate and facultative), the gut norm
    """Keep rows whose oxygen column contains any keyword in 'keep'."""
    col = find_column(meta, "oxygen")
    text = meta[col].astype(str).str.lower()
    mask = pd.Series(False, index=meta.index)
    for word in keep:
        mask = mask | text.str.contains(word.lower(), na=False)
    return meta[mask]

def exclude_genera(meta, genera):
    """Drop rows in the listed genera. It is a fast safety pre-filter to remove
    known pathobiont genera before any modelling."""
    col = find_column(meta, "genus")
    unwanted = {str(g).lower() for g in genera}
    keep = ~meta[col].astype(str).str.lower().isin(unwanted)   # Removes rows with a particular unwanted genus
    return meta[keep]

def search_strains(meta, text):
    """Rows whose name contains the substring to search for MicrobeID/Species/Strain

    Case-insensitive, across every name column that exists, so it works on the
    full AGORA2 file and on smaller tables alike."""
    present = [c for c in NAME_COLUMNS if c in meta.columns]
    if not present:
        raise KeyError (f"no name column among {NAME_COLUMNS}")
    hit = pd.Series(False, index=meta.index)
    for col in present:
        hit = hit | meta[col].astype(str).str.contains(text, case=False, na=False)
    return meta[hit]

def taxon_counts(meta, rank):
    """Returns the number of strains per category of a taxonomic rank."""
    col = find_column(meta, rank)
    return meta[col].astype(str).value_counts()
