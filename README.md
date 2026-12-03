# Weight Identifiability Benchmark

This repository contains the reproducible analysis, figures, metadata and diagnostic records for a finite-sample weight-recovery benchmark built from multi-channel remote-sensing-derived data.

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
- `manuscripts/supplementary-tables/`: record-level supplementary result tables used for verification. Submission manuscripts, cover letters, checklists, and internal review responses are excluded from this public archive.
- `references/`: reference evidence table.
- `docs/`: concise analysis design and interpretation boundaries.

## Large output file

The largest tracked file is `analysis/baseline/baseline_core_predictions.npz` at 15.69 MB, below GitHub's 25 MB file-size limit. The earlier large perturbation-prediction file is not part of this candidate package.

## Data and licence boundary

The large common-domain array is not included. It must not be uploaded until the authors confirm that it contains no proprietary or restricted purchased data and that public redistribution is permitted.

Purchased geospatial data, boreholes, monitoring points, geological maps, ArcMap projects, Shapefile components and other restricted source materials are excluded.

## Archived release

The reproducibility package is archived at:

- GitHub Release: https://github.com/zishu206/weight-identifiability-remote-sensing-benchmark/releases/tag/v1.1.0
- Concept DOI: https://doi.org/10.5281/zenodo.24616192

The Concept DOI resolves to the latest archived version. The version-specific DOI is displayed on the Zenodo release page after GitHub Release publication.

## Citation

zishu206 (2026). Weight Identifiability Benchmark, Release v1.1.0 [Software]. Zenodo. https://doi.org/10.5281/zenodo.24616192
