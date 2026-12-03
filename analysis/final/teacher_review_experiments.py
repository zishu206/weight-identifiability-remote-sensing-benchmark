# -*- coding: utf-8 -*-
"""Additional controlled analyses requested by the pre-submission technical review.

The script never overwrites baseline, extended, or buffer records. Each experiment
writes checkpointed CSV files under analysis/final/teacher_review/.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.optimize import minimize
from scipy.special import expit
from scipy.spatial.distance import cdist
from scipy.spatial import ConvexHull
from scipy.stats import spearmanr
from sklearn.base import BaseEstimator, RegressorMixin
from sklearn.inspection import permutation_importance
from sklearn.linear_model import ElasticNet, Ridge
from sklearn.metrics import mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASELINE = ROOT / "analysis" / "baseline"
EXTENDED = ROOT / "analysis" / "extended"
sys.path.insert(0, str(BASELINE))
sys.path.insert(0, str(EXTENDED))
from experiment_lib import (P, alignment_metrics, clean_response, compute_diagnostics,
    extract_x, fit_model, generate_response, make_splits, positive_normalize,
    predict_model, regression_metrics, _sample_from_tiles)
from lib import fit_constrained_multistart, safe_cosine

OUT = HERE / "teacher_review"
CFG = json.loads((BASELINE / "baseline_config.json").read_text(encoding="utf-8"))
W = np.asarray(CFG["true_weights"], dtype=float)
CHANNELS = CFG["channels"]
SIZES = CFG["core"]["sample_sizes"]


def save_rows(rows, name):
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    pd.DataFrame(rows).to_csv(path, index=False, encoding="utf-8-sig")
    return path


def normalized_agreement(a, b):
    qa, qb = positive_normalize(a), positive_normalize(b)
    if not np.all(np.isfinite(qa)) or not np.all(np.isfinite(qb)):
        return {"target_cosine": np.nan, "target_l1_rmse": np.nan, "target_spearman": np.nan}
    return {
        "target_cosine": safe_cosine(qa, qb),
        "target_l1_rmse": float(np.sqrt(np.mean((qa - qb) ** 2))),
        "target_spearman": float(spearmanr(qa, qb).statistic),
    }


def simplex_linear_fit(X, y, seed):
    """Same-scale linear baseline with simplex weights but no oracle link/branch information."""
    n = X.shape[1]
    starts = [np.full(n, 1.0 / n)]
    rng = np.random.default_rng(seed)
    starts += [rng.dirichlet(np.full(n, 2.0)) for _ in range(3)]
    attempts = []
    for start_index, w0 in enumerate(starts):
        b0 = float(np.mean(y - X @ w0))
        x0 = np.concatenate([w0, [b0]])
        def objective(p):
            r = X @ p[:n] + p[-1] - y
            grad = np.concatenate([2 * X.T @ r / len(y), [2 * r.mean()]])
            return float(np.mean(r ** 2)), grad
        eq_jac = np.concatenate([np.ones(n), [0.0]])
        constraint = {"type": "eq", "fun": lambda p: p[:n].sum() - 1.0, "jac": lambda p: eq_jac}
        result = minimize(objective, x0, jac=True, method="SLSQP",
                          bounds=[(0.0, 1.0)] * n + [(None, None)],
                          constraints=[constraint],
                          options={"maxiter": 500, "ftol": 1e-12})
        attempts.append({"start_index": start_index, "success": bool(result.success),
                         "training_loss": float(result.fun), "iterations": int(result.nit),
                         "message": str(result.message), "weights": result.x[:n],
                         "intercept": float(result.x[-1])})
    best = min(attempts, key=lambda a: a["training_loss"])
    return best, attempts


def run_simplex_and_tuning(data):
    rows, starts, tuning = [], [], []
    for rep in range(5):
        split_seed, response_seed = 20270001 + rep, 20280001 + rep
        for protocol in CFG["core"]["protocols"]:
            split, tile_sets = make_splits(data["GR"], data["GC"], protocol, SIZES,
                                           split_seed, CFG["core"]["spatial_block_tiles"], data["tile_score"])
            xs = extract_x(data["X"], split)
            ys, clean, info = generate_response(xs, "linear", CFG["core"]["noise_ratio"], response_seed, CFG)
            best, attempts = simplex_linear_fit(xs["train"], ys["train"], 101)
            pred = xs["test"] @ best["weights"] + best["intercept"]
            rows.append({"repeat": rep, "protocol": protocol, "model": "SimplexLS",
                         "direct_coefficient_rmse": float(np.sqrt(np.mean((best["weights"] - W) ** 2))),
                         "r2": float(r2_score(ys["test"], pred)),
                         "rmse": float(np.sqrt(mean_squared_error(ys["test"], pred))),
                         "optimizer_success": best["success"], "iterations": best["iterations"],
                         "training_loss": best["training_loss"], "noise_sd": info["noise_sd"]})
            for a in attempts:
                starts.append({"repeat": rep, "protocol": protocol, **{k: v for k, v in a.items() if k != "weights"}})
            print(f"SIMPLEX rep={rep} protocol={protocol} rmse={rows[-1]['direct_coefficient_rmse']:.6g}", flush=True)
            save_rows(rows, "simplex_linear_results.csv")
            save_rows(starts, "simplex_linear_all_starts.csv")

            # Training-only, tile-grouped internal validation. Test data never enter selection.
            groups = split["train"][0]
            cv = GroupKFold(n_splits=4)
            candidates = [("Ridge", {"alpha": a}) for a in [0.01, 0.1, 1.0, 10.0, 100.0]]
            candidates += [("ElasticNet", {"alpha": a, "l1_ratio": l1})
                           for a in [0.0001, 0.001, 0.01] for l1 in [0.1, 0.5, 0.9]]
            for family, params in candidates:
                val_losses = []
                for tr, va in cv.split(xs["train"], ys["train"], groups):
                    scaler = StandardScaler().fit(xs["train"][tr])
                    if family == "Ridge":
                        model = Ridge(alpha=params["alpha"])
                    else:
                        model = ElasticNet(alpha=params["alpha"], l1_ratio=params["l1_ratio"],
                                           max_iter=5000, random_state=101)
                    model.fit(scaler.transform(xs["train"][tr]), ys["train"][tr])
                    val_losses.append(mean_squared_error(ys["train"][va], model.predict(scaler.transform(xs["train"][va]))))
                scaler = StandardScaler().fit(xs["train"])
                if family == "Ridge":
                    model = Ridge(alpha=params["alpha"])
                else:
                    model = ElasticNet(alpha=params["alpha"], l1_ratio=params["l1_ratio"],
                                       max_iter=5000, random_state=101)
                model.fit(scaler.transform(xs["train"]), ys["train"])
                raw = model.coef_ / scaler.scale_
                tuning.append({"repeat": rep, "protocol": protocol, "model": f"Tuned{family}",
                               **params, "internal_validation_mse": float(np.mean(val_losses)),
                               "direct_coefficient_rmse": float(np.sqrt(np.mean((raw - W) ** 2))),
                               "r2": float(r2_score(ys["test"], model.predict(scaler.transform(xs["test"]))))})
                save_rows(tuning, "training_only_tuning_all_candidates.csv")
    # One selected row per repeat/protocol/family, minimizing internal validation only.
    all_candidates = pd.DataFrame(tuning)
    selected = all_candidates.loc[all_candidates.groupby(["repeat", "protocol", "model"])["internal_validation_mse"].idxmin()]
    selected.to_csv(OUT / "training_only_tuning_selected.csv", index=False, encoding="utf-8-sig")


def true_gradient(mechanism, X, interaction_strength=1.0, min_offset=0.0):
    grad = np.tile(W, (len(X), 1))
    if mechanism == "interaction":
        grad = grad.copy()
        for coefficient, (i, j) in zip(CFG["interaction_coefficients"], CFG["interaction_columns"]):
            grad[:, i] += interaction_strength * coefficient * X[:, j]
            grad[:, j] += interaction_strength * coefficient * X[:, i]
        return np.mean(np.abs(grad), axis=0)
    if mechanism == "noncompensatory_min":
        grad = 0.5 * grad
        a = X[:, 0]
        b = X[:, 8] + min_offset
        left = a < b
        right = b < a
        tie = ~(left | right)
        grad[left, 0] += 0.5
        grad[right, 8] += 0.5
        grad[tie, 0] += 0.25
        grad[tie, 8] += 0.25
        return np.mean(np.abs(grad), axis=0)
    raise ValueError(mechanism)


def balanced_min_offset(differences, desired):
    """Choose a tie-free offset with the closest attainable strict-active fraction."""
    d = np.asarray(differences, dtype=float)
    unique = np.unique(d)
    if len(unique) < 2:
        return float(unique[0])
    midpoints = (unique[:-1] + unique[1:]) / 2.0
    fractions = np.searchsorted(np.sort(d), midpoints, side="left") / len(d)
    return float(midpoints[np.argmin(np.abs(fractions - desired))])


def custom_clean(mechanism, X, interaction_strength=1.0, min_offset=0.0):
    if mechanism == "interaction":
        extra = np.stack([X[:, i] * X[:, j] for i, j in CFG["interaction_columns"]], axis=1)
        return X @ W + interaction_strength * extra @ np.asarray(CFG["interaction_coefficients"], dtype=float)
    if mechanism == "noncompensatory_min":
        return 0.5 * (X @ W) + 0.5 * np.minimum(X[:, 0], X[:, 8] + min_offset)
    raise ValueError(mechanism)


class RawPredictor(RegressorMixin, BaseEstimator):
    def __init__(self, state=None, mechanism=None, interaction_strength=1.0, min_offset=0.0):
        self.state = state
        self.mechanism = mechanism
        self.interaction_strength = interaction_strength
        self.min_offset = min_offset
    def fit(self, X, y):
        return self
    def predict(self, X):
        if self.state is not None:
            return predict_model(self.state, X)
        return custom_clean(self.mechanism, X, self.interaction_strength, self.min_offset)


def explanation_sample(Xtest):
    rng = np.random.default_rng(CFG["explanation"]["seed"])
    n = min(CFG["explanation"]["test_subsample"], len(Xtest))
    return rng.choice(len(Xtest), size=n, replace=False)


def permutation_pair(state, mechanism, Xe, ye, seed, interaction_strength=1.0, min_offset=0.0):
    kwargs = dict(scoring="neg_root_mean_squared_error",
                  n_repeats=CFG["explanation"]["permutation_repeats"], random_state=seed)
    fitted = permutation_importance(RawPredictor(state=state), Xe, ye, **kwargs).importances_mean
    truth = permutation_importance(RawPredictor(mechanism=mechanism,
        interaction_strength=interaction_strength, min_offset=min_offset), Xe,
        custom_clean(mechanism, Xe, interaction_strength, min_offset), **kwargs).importances_mean
    return fitted, truth


def run_target_and_balance(data):
    records = []
    # Original interaction/hybrid: two model families, both generating-w and matched-target axes.
    for rep in range(5):
        split, _ = make_splits(data["GR"], data["GC"], "random_pixel", SIZES,
                               20270001 + rep, CFG["core"]["spatial_block_tiles"], data["tile_score"])
        xs = extract_x(data["X"], split)
        for mechanism in ["interaction", "noncompensatory_min"]:
            ys, clean, info = generate_response(xs, mechanism, CFG["core"]["noise_ratio"], 20280001 + rep, CFG)
            idx = explanation_sample(xs["test"])
            Xe, ye = xs["test"][idx], ys["test"][idx]
            for model_name in ["RandomForest", "BP"]:
                start = time.time()
                state = fit_model(model_name, xs["train"], ys["train"], mechanism, 101, CFG)
                pred = predict_model(state, xs["test"])
                native = compute_diagnostics(state, xs["test"], ys["test"], CFG, 101)
                primary = "mean_abs_gradient" if model_name == "BP" else "permutation_rmse_increase"
                model_perm, true_perm = permutation_pair(state, mechanism, Xe, ye, 101)
                row = {"design": "original_target_matched", "repeat": rep, "mechanism": mechanism,
                       "model": model_name, "r2": float(r2_score(ys["test"], pred)),
                       "generating_weight_cosine": safe_cosine(positive_normalize(native[primary]), W),
                       "permutation_weight_cosine": safe_cosine(positive_normalize(model_perm), W),
                       **normalized_agreement(model_perm, true_perm),
                       "fit_seconds": time.time() - start}
                if model_name == "BP":
                    row["gradient_target_cosine"] = normalized_agreement(native["mean_abs_gradient"],
                        true_gradient(mechanism, Xe))["target_cosine"]
                records.append(row)
                save_rows(records, "target_matched_and_controlled_records.csv")
                print(f"TARGET rep={rep} mechanism={mechanism} model={model_name} target_cos={row['target_cosine']:.4f}", flush=True)

    # Interaction-strength gradient; the same seeds and test protocol are used at every level.
    for rep in range(5):
        split, _ = make_splits(data["GR"], data["GC"], "random_pixel", SIZES,
                               20270001 + rep, CFG["core"]["spatial_block_tiles"], data["tile_score"])
        xs = extract_x(data["X"], split)
        idx = explanation_sample(xs["test"])
        for strength in [0.0, 0.25, 0.5, 1.0, 2.0]:
            clean = {s: custom_clean("interaction", X, strength) for s, X in xs.items()}
            noise_sd = CFG["core"]["noise_ratio"] * np.std(clean["train"])
            rng = np.random.default_rng(20280001 + rep)
            noise = {s: rng.normal(size=len(clean[s])) for s in ("train", "validation", "test")}
            ys = {s: clean[s] + noise_sd * noise[s] for s in clean}
            state = fit_model("RandomForest", xs["train"], ys["train"], "interaction", 101, CFG)
            model_perm, true_perm = permutation_pair(state, "interaction", xs["test"][idx], ys["test"][idx], 101, strength)
            records.append({"design": "interaction_strength", "repeat": rep, "mechanism": "interaction",
                            "model": "RandomForest", "interaction_strength": strength, "noise_sd": noise_sd,
                            "r2": float(r2_score(ys["test"], predict_model(state, xs["test"]))),
                            "generating_weight_cosine": safe_cosine(positive_normalize(model_perm), W),
                            **normalized_agreement(model_perm, true_perm)})
            save_rows(records, "target_matched_and_controlled_records.csv")
            print(f"INTERACTION rep={rep} strength={strength}", flush=True)

    # Branch balance changes only the offset inside min(NLI, NWDI + delta), not model inputs or Xw.
    for rep in range(5):
        split, _ = make_splits(data["GR"], data["GC"], "random_pixel", SIZES,
                               20270001 + rep, CFG["core"]["spatial_block_tiles"], data["tile_score"])
        xs = extract_x(data["X"], split)
        idx = explanation_sample(xs["test"])
        for desired in [0.25, 0.50, 0.75]:
            delta = balanced_min_offset(xs["train"][:, 0] - xs["train"][:, 8], desired)
            clean = {s: custom_clean("noncompensatory_min", X, min_offset=delta) for s, X in xs.items()}
            noise_sd = CFG["core"]["noise_ratio"] * np.std(clean["train"])
            rng = np.random.default_rng(20280001 + rep)
            noise = {s: rng.normal(size=len(clean[s])) for s in ("train", "validation", "test")}
            ys = {s: clean[s] + noise_sd * noise[s] for s in clean}
            state = fit_model("RandomForest", xs["train"], ys["train"], "noncompensatory_min", 101, CFG)
            model_perm, true_perm = permutation_pair(state, "noncompensatory_min", xs["test"][idx], ys["test"][idx], 101, min_offset=delta)
            row = {"design": "minimum_branch_balance", "repeat": rep, "mechanism": "noncompensatory_min",
                   "model": "RandomForest", "desired_nli_active": desired, "min_offset": delta,
                   "noise_sd": noise_sd, "r2": float(r2_score(ys["test"], predict_model(state, xs["test"]))),
                   "generating_weight_cosine": safe_cosine(positive_normalize(model_perm), W),
                   **normalized_agreement(model_perm, true_perm)}
            for subset in ["train", "test"]:
                X = xs[subset]
                active = X[:, 0] < X[:, 8] + delta
                row[f"{subset}_nli_active_fraction"] = float(active.mean())
                row[f"{subset}_near_equal_fraction"] = float(np.mean(np.abs(X[:, 0] - X[:, 8] - delta) <= 1e-6))
                row[f"{subset}_nli_mean"] = float(X[:, 0].mean())
                row[f"{subset}_linear_branch_variance"] = float(np.var(0.5 * X @ W))
                row[f"{subset}_minimum_branch_variance"] = float(np.var(0.5 * np.minimum(X[:, 0], X[:, 8] + delta)))
            records.append(row)
            save_rows(records, "target_matched_and_controlled_records.csv")
            print(f"BALANCE rep={rep} desired={desired} delta={delta:.4f}", flush=True)


def run_balance_only(data):
    """Replace only the branch-balance rows after the discrete-tie correction."""
    records = []
    path = OUT / "target_matched_and_controlled_records.csv"
    original = pd.read_csv(path)
    if len(original[original.design == "minimum_branch_balance"]) != 15:
        raise ValueError("Expected 15 pre-correction balance rows")
    for rep in range(5):
        split, _ = make_splits(data["GR"], data["GC"], "random_pixel", SIZES,
                               20270001 + rep, CFG["core"]["spatial_block_tiles"], data["tile_score"])
        xs = extract_x(data["X"], split)
        idx = explanation_sample(xs["test"])
        for desired in [0.25, 0.50, 0.75]:
            delta = balanced_min_offset(xs["train"][:, 0] - xs["train"][:, 8], desired)
            clean = {s: custom_clean("noncompensatory_min", X, min_offset=delta) for s, X in xs.items()}
            noise_sd = CFG["core"]["noise_ratio"] * np.std(clean["train"])
            rng = np.random.default_rng(20280001 + rep)
            noise = {s: rng.normal(size=len(clean[s])) for s in ("train", "validation", "test")}
            ys = {s: clean[s] + noise_sd * noise[s] for s in clean}
            state = fit_model("RandomForest", xs["train"], ys["train"], "noncompensatory_min", 101, CFG)
            model_perm, true_perm = permutation_pair(state, "noncompensatory_min", xs["test"][idx], ys["test"][idx], 101, min_offset=delta)
            row = {"design": "minimum_branch_balance", "repeat": rep, "mechanism": "noncompensatory_min",
                   "model": "RandomForest", "desired_nli_active": desired, "min_offset": delta,
                   "noise_sd": noise_sd, "r2": float(r2_score(ys["test"], predict_model(state, xs["test"]))),
                   "generating_weight_cosine": safe_cosine(positive_normalize(model_perm), W),
                   **normalized_agreement(model_perm, true_perm)}
            for subset in ["train", "test"]:
                X = xs[subset]
                active = X[:, 0] < X[:, 8] + delta
                row[f"{subset}_nli_active_fraction"] = float(active.mean())
                row[f"{subset}_near_equal_fraction"] = float(np.mean(np.abs(X[:, 0] - X[:, 8] - delta) <= 1e-6))
                row[f"{subset}_nli_mean"] = float(X[:, 0].mean())
                row[f"{subset}_linear_branch_variance"] = float(np.var(0.5 * X @ W))
                row[f"{subset}_minimum_branch_variance"] = float(np.var(0.5 * np.minimum(X[:, 0], X[:, 8] + delta)))
            records.append(row)
            other = original[original.design != "minimum_branch_balance"]
            pd.concat([other, pd.DataFrame(records)], ignore_index=True).to_csv(path, index=False, encoding="utf-8-sig")
            print(f"BALANCE corrected rep={rep} desired={desired} delta={delta:.6f} active={row['train_nli_active_fraction']:.6f}", flush=True)


def farthest_point_subset(ids, GR, GC, n, seed):
    ids = np.asarray(ids, dtype=int)
    if len(ids) <= n:
        return ids
    coords = np.column_stack([GR[ids], GC[ids]]).astype(float)
    rng = np.random.default_rng(seed)
    chosen = [int(rng.integers(len(ids)))]
    min_d = cdist(coords, coords[chosen]).ravel()
    while len(chosen) < n:
        nxt = int(np.argmax(min_d))
        chosen.append(nxt)
        min_d = np.minimum(min_d, cdist(coords, coords[[nxt]]).ravel())
    return ids[np.asarray(chosen)]


def run_support_matched(data, metadata):
    rows, coverage, channel_support = [], [], []
    transformer = Transformer.from_crs("EPSG:4326", "EPSG:32651", always_xy=True)
    a = float(metadata["affine"]["a"]) if "affine" in metadata else 0.00026949458523585647
    e = float(metadata["affine"]["e"]) if "affine" in metadata else -a
    origin_x = float(metadata["affine"].get("c", 119.30767833518078)) if "affine" in metadata else 119.30767833518078
    origin_y = float(metadata["affine"].get("f", 24.95978000078932)) if "affine" in metadata else 24.95978000078932
    lon = origin_x + a * 128 * (data["GC"] + 0.5)
    lat = origin_y + e * 128 * (data["GR"] + 0.5)
    xm, ym = transformer.transform(lon, lat)
    xy = np.column_stack([xm, ym])
    for rep in range(5):
        split_seed, response_seed = 20270001 + rep, 20280001 + rep
        base_split, base_tiles = make_splits(data["GR"], data["GC"], "spatial_block", SIZES,
                                             split_seed, CFG["core"]["spatial_block_tiles"], data["tile_score"])
        base_xs = extract_x(data["X"], base_split)
        base_ys, _, base_info = generate_response(base_xs, "linear", CFG["core"]["noise_ratio"], response_seed, CFG)
        heldout = np.asarray(sorted(base_tiles["validation"] | base_tiles["test"]), dtype=int)
        all_train = np.asarray(sorted(base_tiles["train"]), dtype=int)
        retained = {}
        for buffer_tiles in [0, 1, 2, 4]:
            d = np.maximum(np.abs(data["GR"][all_train, None] - data["GR"][heldout][None, :]),
                           np.abs(data["GC"][all_train, None] - data["GC"][heldout][None, :]))
            retained[buffer_tiles] = all_train if buffer_tiles == 0 else all_train[np.min(d, axis=1) > buffer_tiles]
        n_match = min(len(v) for v in retained.values())
        for buffer_tiles in [0, 1, 2, 4]:
            selected = farthest_point_subset(retained[buffer_tiles], data["GR"], data["GC"], n_match, split_seed + 991)
            rng = np.random.default_rng(split_seed + 99001)
            split = {"train": _sample_from_tiles(selected, SIZES["train"], rng),
                     "validation": base_split["validation"], "test": base_split["test"]}
            xs = extract_x(data["X"], split)
            clean = {s: clean_response("linear", X, CFG) for s, X in xs.items()}
            rng_response = np.random.default_rng(response_seed)
            noise = {s: rng_response.normal(size=len(clean[s])) for s in ("train", "validation", "test")}
            ys = {s: clean[s] + base_info["noise_sd"] * noise[s] for s in clean}
            assert np.array_equal(ys["test"], base_ys["test"])
            for subset in ["validation", "test"]:
                ids = np.asarray(sorted(base_tiles[subset]), dtype=int)
                distances = cdist(xy[ids], xy[selected])
                nearest = distances.min(axis=1)
                coverage.append({"repeat": rep, "buffer_tiles": buffer_tiles, "subset": subset,
                                 "n_train_tiles": len(selected), "minimum_nearest_m": float(nearest.min()),
                                 "median_nearest_m": float(np.median(nearest)), "maximum_nearest_m": float(nearest.max())})
            hull_area = np.nan
            if len(selected) >= 3:
                try:
                    hull_area = float(ConvexHull(xy[selected]).volume)
                except Exception:
                    pass
            pair_d = cdist(xy[selected], xy[selected])
            coverage.append({"repeat": rep, "buffer_tiles": buffer_tiles, "subset": "train_support",
                             "n_train_tiles": len(selected), "center_convex_hull_m2": hull_area,
                             "maximum_centre_span_m": float(pair_d.max()),
                             "retained_fraction_of_original_train": float(len(selected) / len(all_train))})
            for j, channel in enumerate(CHANNELS):
                values = xs["train"][:, j]
                channel_support.append({"repeat": rep, "buffer_tiles": buffer_tiles, "channel": channel,
                                        "mean": float(values.mean()), "std": float(values.std()),
                                        "min": float(values.min()), "max": float(values.max())})
            for model_name in ["Ridge", "Constrained", "RandomForest"]:
                state = fit_constrained_multistart(xs["train"], ys["train"], "linear", 101, CFG) if model_name == "Constrained" else fit_model(model_name, xs["train"], ys["train"], "linear", 101, CFG)
                if model_name == "Constrained":
                    values = state["params"]["weights"]
                elif model_name == "Ridge":
                    values = state["model"].coef_ / state["scaler"].scale_
                else:
                    values = compute_diagnostics(state, xs["test"], ys["test"], CFG, 101)["permutation_rmse_increase"]
                rows.append({"repeat": rep, "buffer_tiles": buffer_tiles, "model": model_name,
                             "n_train_tiles": len(selected), "direct_coefficient_rmse": float(np.sqrt(np.mean((values - W) ** 2))) if model_name != "RandomForest" else np.nan,
                             "r2": float(r2_score(ys["test"], predict_model(state, xs["test"]))),
                             "rmse": float(np.sqrt(mean_squared_error(ys["test"], predict_model(state, xs["test"]))))})
                save_rows(rows, "support_matched_results.csv")
                save_rows(coverage, "support_matched_coverage_metric.csv")
                save_rows(channel_support, "support_matched_channel_support.csv")
            print(f"SUPPORT rep={rep} buffer={buffer_tiles} matched_tiles={n_match}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Authorized common_domain.npz")
    parser.add_argument("--experiment", choices=["simplex", "target", "balance", "support", "all"], default="all")
    args = parser.parse_args()
    data_path = args.data.resolve()
    with np.load(data_path, allow_pickle=False) as z:
        data = {k: z[k] for k in z.files}
        data["tile_score"] = np.mean(data["X"][:, 0], axis=(1, 2), dtype=np.float64)
        metadata_path = HERE / "source_geotiff_metadata.json"
        metadata = json.loads(metadata_path.read_text(encoding="utf-8")) if metadata_path.exists() else {}
        if args.experiment in ["simplex", "all"]:
            run_simplex_and_tuning(data)
        if args.experiment in ["target", "all"]:
            run_target_and_balance(data)
        if args.experiment in ["balance"]:
            run_balance_only(data)
        if args.experiment in ["support", "all"]:
            run_support_matched(data, metadata)


if __name__ == "__main__":
    main()
