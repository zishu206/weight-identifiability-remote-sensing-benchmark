# -*- coding: utf-8 -*-
"""Clean-environment synthetic smoke test; no restricted or real EO data are used."""
from pathlib import Path
import json
import sys
import hashlib
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASELINE = ROOT / "analysis" / "baseline"
sys.path.insert(0, str(BASELINE))
sys.path.insert(0, str(ROOT / "analysis" / "extended"))
from experiment_lib import (alignment_metrics, clean_response, compute_diagnostics,
    extract_x, fit_model, generate_response, make_splits, predict_model, regression_metrics)
from lib import fit_constrained_multistart

OUT = HERE / "smoke_test_output"
CFG = json.loads((BASELINE / "baseline_config.json").read_text(encoding="utf-8"))
CFG["core"]["sample_sizes"] = {"train": 1000, "validation": 400, "test": 400}
CFG["models"]["bp"]["max_iter"] = 50
CFG["models"]["bp"]["n_iter_no_change"] = 10
CFG["models"]["random_forest"]["n_jobs"] = 1
CFG["explanation"]["test_subsample"] = 100
CFG["explanation"]["permutation_repeats"] = 1
MODEL_KEYS = {"Ridge": "ridge", "ElasticNet": "elastic_net", "RandomForest": "rf", "BP": "bp", "GAM": "gam", "Constrained": "constrained"}
PRIMARY = {"Ridge": "raw_coefficients", "ElasticNet": "raw_coefficients", "RandomForest": "permutation_rmse_increase", "BP": "mean_abs_gradient", "GAM": "additive_component_sd", "Constrained": "explicit_structured_weight"}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261128)
    GR, GC = np.meshgrid(np.arange(6), np.arange(6), indexing="ij")
    GR, GC = GR.ravel(), GC.ravel()
    # Synthetic correlated tabular channels solely for interface and execution testing.
    latent = rng.normal(size=(36, 13, 128, 128)).astype(np.float32)
    X = np.empty_like(latent)
    for j in range(13):
        X[:, j] = 0.55 * latent[:, j] + 0.35 * latent[:, max(0, j-1)] + 0.1 * latent[:, (j+1) % 13]
    lo = X.min(axis=(0, 2, 3), keepdims=True)
    hi = X.max(axis=(0, 2, 3), keepdims=True)
    X = ((X - lo) / (hi - lo)).astype(np.float32)
    data = {"X": X, "GR": GR, "GC": GC}
    rows = []
    for protocol in ["random_pixel", "spatial_block"]:
        split, _ = make_splits(GR, GC, protocol, CFG["core"]["sample_sizes"], 20270001, 4, X[:, 0].mean(axis=(1, 2)))
        xs = extract_x(X, split)
        ys, _, _ = generate_response(xs, "linear", 0.1, 20280001, CFG)
        for model_name in {"ridge": "Ridge", "elastic_net": "ElasticNet", "rf": "RandomForest", "bp": "BP", "gam": "GAM", "constrained": "Constrained"}.values():
            state = fit_constrained_multistart(xs["train"], ys["train"], "linear", 101, CFG, n_random=1) if model_name == "Constrained" else fit_model(model_name, xs["train"], ys["train"], "linear", 101, CFG)
            pred = predict_model(state, xs["test"])
            diagnostics = compute_diagnostics(state, xs["test"], ys["test"], CFG, 101)
            primary = PRIMARY[model_name]
            values = state["params"]["weights"] if model_name == "Constrained" else state["model"].coef_ / state["scaler"].scale_ if model_name in ["Ridge", "ElasticNet"] else diagnostics[primary]
            rows.append({"protocol": protocol, "model": model_name, **regression_metrics(ys["test"], pred), **alignment_metrics(values, np.asarray(CFG["true_weights"], dtype=float)), "optimizer_success": bool(state["success"])})
            pd.DataFrame(rows).to_csv(OUT / "smoke_results.csv", index=False, encoding="utf-8-sig")
    manifest = {"data_type": "deterministic synthetic tabular channels; not real EO data",
                "seed": 20261128, "tile_shape": [36, 13, 128, 128],
                "sample_sizes": CFG["core"]["sample_sizes"], "fit_count": len(rows),
                "all_finite_r2": bool(np.isfinite([r["r2"] for r in rows]).all()),
                "result_sha256": hashlib.sha256((OUT / "smoke_results.csv").read_bytes()).hexdigest()}
    (OUT / "smoke_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False))


if __name__ == "__main__":
    main()
