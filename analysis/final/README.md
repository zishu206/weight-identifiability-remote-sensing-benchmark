# Final Reproduction Guide

## Recompute from saved records

Run from the repository root:

```powershell
python analysis/final/reproduce.py
```

This rebuilds the summary tables and final figures from saved diagnostic records. It does not require the large common-domain array.

## Refit buffered experiments

The common-domain array is supplied separately because its redistribution rights are not confirmed:

```powershell
python analysis/final/reproduce.py --refit --data "path/to/common_domain.npz"
```

The expected SHA-256 of the separately supplied array is:

```text
2D16B1DEC086341B1423307857C8058AD318E462E5F5389A5F4CBD5D2CCDC43F
```

## Key files

- `run_buffer.py`: frozen buffered spatial-block experiment.
- `analyze_static.py`: uncertainty, paired comparisons and bias-variance summaries.
- `analyze_buffer.py`: buffered-fit, coverage and nearest-distance summaries.
- `plot_final.py`: final figures and figure manifest.
- `spatial_reference_mapping.json`: machine-readable coordinate and tile mapping.
- `Table_S19_tile_geographic_bounds.csv`: tile-level geographic bounds.

## Interpretation boundary

Buffered distances are grid-based Chebyshev diagnostics. They are not calibrated geographic distances, variograms or proofs of spatial independence.
