# Analysis Design

## Objective

The benchmark evaluates finite-sample weight recovery and post-hoc diagnostic alignment for multi-channel remote-sensing-derived data. It does not claim global statistical identifiability.

## Data scope

The public repository contains code, documentation, figures, metadata and saved diagnostic records. The large common-domain array is not included because its redistribution rights have not yet been confirmed.

Proprietary purchased geospatial data, boreholes, monitoring points, geological maps, ArcMap projects and Shapefile components are excluded.

## Spatial design

The analysis uses tile-disjoint index-based spatial blocking. Tile indices are not geographic coordinates. Buffered spatial blocks remove training tiles within a specified Chebyshev tile distance of validation or test tiles.

The coordinate reference system, affine transformation and tile-level geographic bounds are documented in:

- `manuscripts/supplementary-tables/Table_S19_tile_geographic_bounds.csv`;
- `analysis/final/spatial_reference_mapping.json`.

## Reproduction

To recompute summaries and figures from saved records:

```powershell
python analysis/final/reproduce.py
```

To refit the buffered experiments, supply the separately archived common-domain array:

```powershell
python analysis/final/reproduce.py --refit --data "path/to/common_domain.npz"
```

## Interpretation boundary

Spatial distance diagnostics are grid-based protocols. They are not calibrated geographic distances, variograms or proofs of spatial independence. Post-hoc diagnostic vectors are target-specific and must not be treated as interchangeable weight estimates.
