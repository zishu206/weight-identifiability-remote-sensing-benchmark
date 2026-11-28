# Weight Identifiability Benchmark

This repository contains the reproducible analysis, bilingual manuscripts, figures, metadata and diagnostic records for a finite-sample weight-recovery benchmark built from multi-channel remote-sensing-derived data.

## Quick start

Install dependencies:

```powershell
python -m pip install -r requirements.txt
```

Recompute the final summaries and figures from saved records:

```powershell
python analysis/final/reproduce.py
```

To refit the buffered experiments, supply the separately archived common-domain array:

```powershell
python analysis/final/reproduce.py --refit --data "path/to/common_domain.npz"
```

## Repository structure

- `analysis/baseline/`: baseline configuration, saved outputs and core analysis library.
- `analysis/extended/`: extended diagnostic records and constrained optimization utilities.
- `analysis/final/`: final reproduction scripts, spatial-reference metadata and buffered-analysis records.
- `figures/extended/`: extended-stage figures.
- `figures/final/`: final manuscript figures.
- `manuscripts/`: English and Chinese manuscripts, review responses, supplementary materials and supplementary tables.
- `references/`: reference evidence table.
- `docs/`: concise analysis design and interpretation boundaries.

## Large output file

The 80.57 MB file `analysis/baseline/baseline_perturbation_predictions.npz` exceeds GitHub's 25 MB web-upload limit for the normal repository. It is included in the archived Release reproducibility package and does not need to be uploaded through the repository file view.

## Data and licence boundary

The large common-domain array is not included. It must not be uploaded until the authors confirm that it contains no proprietary or restricted purchased data and that public redistribution is permitted.

Purchased geospatial data, boreholes, monitoring points, geological maps, ArcMap projects, Shapefile components and other restricted source materials are excluded.

## Citation

The repository URL, Release tag, archived DOI and licence are intentionally left as placeholders until the real public records are created.
