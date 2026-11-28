from pathlib import Path
import json
import numpy as np
import pandas as pd

W = Path(__file__).resolve().parent
new = pd.read_csv(W / "buffer_results.csv")
fits = pd.read_csv(W / "buffer_fit_records.csv")
vecs = pd.read_csv(W / "buffer_vectors.csv")
base = pd.read_csv(W.parent / "extended" / "recovery_results.csv")
base = base[base.protocol.eq("spatial_block")].copy()
base["buffer_tiles"] = 0
assert len(new) == 675 and len(fits) == 450 and len(vecs) == 8775
assert len(base) == 225
assert fits.optimizer_success.all()
assert new.n_train.eq(12000).all()
assert new.buffer_tiles.isin([1, 2, 4]).all()
key = ["repeat", "split_seed", "response_seed", "buffer_tiles", "mechanism", "protocol", "model"]
assert not new.duplicated(key + ["diagnostic"]).any()
assert not fits.duplicated(key).any()
allr = pd.concat([base, new], ignore_index=True, sort=False)
assert len(allr) == 900
allr.to_csv(W / "all_buffer_results.csv", index=False)

agg = dict(
    n_replicates=("repeat", "nunique"),
    direct_rmse_median=("direct_coefficient_rmse", "median"),
    direct_rmse_min=("direct_coefficient_rmse", "min"),
    direct_rmse_max=("direct_coefficient_rmse", "max"),
)
direct = allr[allr.direct_coefficient_rmse.notna()].groupby(
    ["mechanism", "protocol", "model", "buffer_tiles"], as_index=False
).agg(**agg)
direct["nrmse_uniform_median"] = direct.direct_rmse_median / 0.03538461538461538
direct.to_csv(W / "buffer_direct_recovery_summary.csv", index=False)
assert len(direct) == 28

pred = allr.groupby(["mechanism", "protocol", "model", "buffer_tiles"], as_index=False).agg(
    n_replicates=("repeat", "nunique"),
    r2_median=("r2", "median"), r2_min=("r2", "min"), r2_max=("r2", "max"),
    rmse_median=("rmse", "median"), rmse_min=("rmse", "min"), rmse_max=("rmse", "max"),
    clean_rmse_median=("clean_function_rmse", "median"),
    clean_rmse_min=("clean_function_rmse", "min"), clean_rmse_max=("clean_function_rmse", "max"),
)
pred.to_csv(W / "buffer_prediction_summary.csv", index=False)
assert len(pred) == 120

primary = {
    ("GAM", "additive_component_sd"), ("BP", "mean_abs_gradient"),
    ("RandomForest", "permutation_rmse_increase"), ("Ridge", "raw_linear_coefficient"),
    ("ElasticNet", "raw_linear_coefficient"), ("Constrained", "explicit_structured_weight"),
}
diag = allr[[tuple(x) in primary for x in zip(allr.model, allr.diagnostic)]].copy()
diag_summary = diag.groupby(["mechanism", "model", "buffer_tiles"], as_index=False).agg(
    n_replicates=("repeat", "nunique"),
    cosine_median=("positive_normalized_cosine", "median"),
    cosine_min=("positive_normalized_cosine", "min"),
    cosine_max=("positive_normalized_cosine", "max"),
    alignment_rmse_median=("alignment_rmse", "median"),
)
diag_summary.to_csv(W / "buffer_diagnostic_summary.csv", index=False)

sd = pd.read_csv(W / "buffer_split_diagnostics.csv")
train = sd[sd.subset.eq("train")].copy()
coverage = train.groupby("buffer_tiles").agg(
    train_tiles_min=("n_tiles", "min"), train_tiles_median=("n_tiles", "median"),
    train_tiles_max=("n_tiles", "max"),
    retained_fraction_min=("retained_fraction_of_original_train", "min"),
    retained_fraction_median=("retained_fraction_of_original_train", "median"),
    retained_fraction_max=("retained_fraction_of_original_train", "max"),
)
near = sd[sd.subset.str.contains("to_train")].copy()
for c in ["minimum_distance", "median_distance", "maximum_distance"]:
    near[c.replace("distance", "tiles")] = near[c] / 128.0
nearest = near.groupby(["buffer_tiles", "subset"]).agg(
    nearest_min_tiles=("minimum_tiles", "min"),
    nearest_median_of_group_medians_tiles=("median_tiles", "median"),
    nearest_max_tiles=("maximum_tiles", "max"),
).reset_index()
coverage.reset_index().to_csv(W / "buffer_coverage_summary.csv", index=False)
nearest.to_csv(W / "buffer_nearest_distance_summary.csv", index=False)

corr = pd.read_csv(W / "spatial_distance_correlation.csv")
assert set(corr.chebyshev_tile_distance) == set(range(1, 9))
pc1 = corr[corr.variable.eq("PC1")].set_index("chebyshev_tile_distance").pair_pearson_r
channels = corr[~corr.variable.eq("PC1")].groupby("chebyshev_tile_distance").pair_pearson_r.agg(["min", "median", "max"])
channels.to_csv(W / "spatial_channel_correlation_summary.csv")

lin = direct[direct.mechanism.eq("linear")].set_index(["model", "buffer_tiles"])
def direct_at(model, buffer):
    return float(lin.loc[(model, buffer), "direct_rmse_median"])
rf = pred[pred.model.eq("RandomForest")].set_index(["mechanism", "buffer_tiles"])
mlp = pred[pred.model.eq("BP")].set_index(["mechanism", "buffer_tiles"])
key_results = {
    "status": "completed",
    "new_fits": int(len(fits)), "new_diagnostic_records": int(len(new)),
    "new_vector_records": int(len(vecs)), "all_optimizer_success": bool(fits.optimizer_success.all()),
    "coverage": json.loads(coverage.reset_index().to_json(orient="records")),
    "nearest_distance": json.loads(nearest.to_json(orient="records")),
    "pc1_correlation_distance_1": float(pc1.loc[1]),
    "pc1_correlation_distance_8": float(pc1.loc[8]),
    "linear_direct_rmse_median_by_buffer": {
        model: [direct_at(model, b) for b in [0, 1, 2, 4]]
        for model in ["Ridge", "ElasticNet", "Constrained"]
    },
    "random_forest_linear_r2_median_by_buffer": [float(rf.loc[("linear", b), "r2_median"]) for b in [0, 1, 2, 4]],
    "random_forest_hybrid_r2_median_by_buffer": [float(rf.loc[("noncompensatory_min", b), "r2_median"]) for b in [0, 1, 2, 4]],
    "mlp_hybrid_r2_median_by_buffer": [float(mlp.loc[("noncompensatory_min", b), "r2_median"]) for b in [0, 1, 2, 4]],
    "mlp_hybrid_clean_rmse_median_by_buffer": [float(mlp.loc[("noncompensatory_min", b), "clean_rmse_median"]) for b in [0, 1, 2, 4]],
}
(W / "buffer_key_results.json").write_text(json.dumps(key_results, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(key_results, ensure_ascii=False))
