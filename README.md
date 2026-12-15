# lbpscreen

**In silico screening of bacterial strains for live biotherapeutic products (LBPs) using genome-scale metabolic models (GEMs).**

`lbpscreen` is a Python package that screens AGORA2 reconstructions to shortlist
candidate bacterial strains for a live biotherapeutic applications to target gut-related
diseases. Running example here is inflammatory bowel disease (IBD), but by swapping the
evidence table and targets the same tools apply to any indication (e.g. Parkinson's Disease).

## What it does
- **Acquire & load** AGORA2 models in any format (SBML, JSON, MATLAB), with ID harmonization.
- **Shortlist** candidates from ~7,300 strains by taxonomy, oxygen tolerance, disease evidence, and safety.
- **Quality-check** models (size, growth, mass/charge balance).
- **Functionally screen** single strains for disease-relevant products (e.g. the SCFA butyrate).
- **Apply diets** (VMH diets + an essential-nutrient supplement) under anaerobic gut conditions.
- **Safety pre-filter** against a curated pathogen/pathobiont blacklist.

## Install
```bash
conda create -n gemlbp python=3.11 cobra pandas -c conda-forge
conda activate gemlbp
pip install -e ".[dev]"
```

## Quickstart
```python
import lbpscreen as lbp

meta = lbp.agora2_metadata()                               # bundled AGORA2 v2.01 metadata
shortlist, funnel = lbp.build_shortlist(                   # 7302 -> ranked candidates
    meta, role_points={"butyrate": 2.0}, top=15,
    controls={"Escherichia_coli_Nissle_1917": "positive_control",
              "Enterococcus_faecalis_MMH594": "negative_control"})

models = {p.stem.replace("_AGORA2_v2.01", ""): lbp.read_model(p)
          for p in __import__("pathlib").Path("data/raw/agora2_candidates").glob("*.xml")}

lbp.quality_report(models)                                 # QC
diet = lbp.load_diet("data/raw/diets/high-protein.csv")
lbp.screen_on_diet(models, diet)                           # SCFA production under a gut diet
```

## Package structure
| Module | Purpose |
|---|---|
| `io` | load models (any format), harmonize IDs, gene labels |
| `search`, `gpr`, `genes`, `blast` | metabolite/reaction search, gene–reaction rules, gene IDs, BLAST |
| `shortlist` | taxonomy / oxygen filters over AGORA2 metadata |
| `evidence` | disease-evidence scoring (disease-agnostic) |
| `safety` | taxonomy-based pathogen/pathobiont pre-filter |
| `acquire` | check & verify downloaded models |
| `pipeline` | build + save the reproducible shortlist and manifest |
| `analysis` | growth diagnosis, biomass precursor test, curation |
| `quality` | mass/charge balance, quality report |
| `screen` | FBA growth, flux variability, essential genes |
| `production` | single-strain functional screening (SCFAs) |
| `media` | VMH diets, anaerobic gut medium, essential-nutrient supplement |

## Data sources
Models and metadata: **AGORA2 v2.01**, Virtual Metabolic Human (https://www.vmh.life).
Please cite Heinken et al. (2023), *Nat Biotechnol* 41:1320–1331 (AGORA2).
Model files are **not** redistributed with this package; download them from VMH.

## Status
Working: acquisition, shortlisting, safety, QC, single-strain screening, diets (62+ tests passing).
In progress: community/pairwise modeling, genome-level safety (AMR/virulence BLAST),
sensitivity/robustness analysis, formal gap-fill to replace provisional lipid-sink curation.

## Tests
```bash
pytest -q
```

---
Author: Francis John Raymundo — MBB 390 (Bioinformatics & Systems Biology) project.
