# Frozen Final Analysis Design

## Uncertainty and recovery scale

The final analysis uses five independent split/response replicates. Model seed 101 is held fixed, so multiple diagnostics from one fitted model are not treated as independent samples.

For each mechanism, protocol and model, the records report direct RMSE, cosine, Spearman correlation, bootstrap intervals and paired comparisons. The uniform and zero vectors are retained as naive references.

## Buffered spatial blocks

Buffer widths are fixed at 1, 2 and 4 tiles; zero-buffer results reuse the saved spatial-block records. Training tiles within a specified Chebyshev tile distance of validation or test tiles are excluded.

Validation and test tile identities remain unchanged. Each buffered training set uses at most 12,000 samples. Noise scale and noise sequences are fixed across buffer widths so that validation and test responses remain identical.

The final buffered experiment contains 450 new fits across five mechanisms, six models, five replicates and three non-zero buffer widths.

## Distance diagnostics

Tile-level distance-lag correlations are calculated for Chebyshev distances 1–8. These are grid-based diagnostics, not calibrated geographic distances or variograms.

## Reporting boundary

The analysis does not claim global statistical identifiability, spatial independence, regional transferability or algorithm correctness. Post-hoc diagnostic vectors are target-specific and cannot be interpreted as interchangeable weight estimates.
