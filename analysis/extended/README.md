# Extended Analysis Records

This directory contains saved extended-stage diagnostic records and the constrained optimization library used by the final analysis.

## Contents

- `lib.py`: constrained multistart and estimand utilities.
- `recovery_*.csv`: model-level recovery and diagnostic records.
- `branch_*.csv`: branch activation and prediction-error records.
- `data_provenance.md`: provenance and metadata limitations.
- `verification.md` and `verification.json`: saved verification records.

The large common-domain array is not included. Final reproduction is controlled from `analysis/final/reproduce.py`.
