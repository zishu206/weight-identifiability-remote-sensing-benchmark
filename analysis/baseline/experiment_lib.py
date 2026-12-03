# -*- coding: utf-8 -*-
"""Shared, independent implementation for the frozen identifiability experiments."""
from __future__ import annotations

import hashlib
import time
import warnings

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.inspection import permutation_importance
from sklearn.linear_model import ElasticNet, Ridge
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import SplineTransformer, StandardScaler

P = 128
MECHANISM_SCOPES = {
    "linear": "global_generating_weight",
    "monotonic_logistic": "latent_index_direction",
    "nonlinear_additive": "additive_generating_weight",
    "interaction": "main_effect_coefficient_not_total_importance",
    "noncompensatory_min": "branch_coefficient_not_total_importance",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest().upper()


def positive_normalize(v):
    q = np.clip(np.asarray(v, dtype=np.float64), 0.0, None)
    s = q.sum()
    return q / s if np.isfinite(s) and s > 0 else np.full_like(q, np.nan, dtype=np.float64)


def alignment_metrics(q, w):
    if not np.all(np.isfinite(q)):
        return {"alignment_rmse": np.nan, "alignment_cosine": np.nan, "alignment_spearman": np.nan,
                "top1_hit": False, "top3_overlap": 0}
    return {
        "alignment_rmse": float(np.sqrt(np.mean((q - w) ** 2))),
        "alignment_cosine": float(np.dot(q, w) / (np.linalg.norm(q) * np.linalg.norm(w))),
        "alignment_spearman": float(spearmanr(q, w).statistic),
        "top1_hit": bool(np.argmax(q) == np.argmax(w)),
        "top3_overlap": int(len(set(np.argsort(-q)[:3]) & set(np.argsort(-w)[:3]))),
    }


def regression_metrics(y, pred):
    return {"rmse": float(np.sqrt(mean_squared_error(y, pred))),
            "mae": float(mean_absolute_error(y, pred)), "r2": float(r2_score(y, pred))}


def _sample_from_tiles(tile_ids, n, rng):
    flat = rng.choice(len(tile_ids) * P * P, size=n, replace=False)
    local, rem = np.divmod(flat, P * P)
    rr, cc = np.divmod(rem, P)
    return tile_ids[local], rr.astype(np.int16), cc.astype(np.int16)


def make_splits(GR, GC, protocol, sizes, split_seed, block_tiles=4, tile_score=None):
    rng = np.random.default_rng(split_seed)
    result = {}
    tile_sets = {}
    if protocol == "random_pixel":
        total = sum(sizes.values())
        flat = rng.choice(len(GR) * P * P, size=total, replace=False)
        tile, rem = np.divmod(flat, P * P)
        rr, cc = np.divmod(rem, P)
        start = 0
        for subset in ("train", "validation", "test"):
            stop = start + sizes[subset]
            result[subset] = (tile[start:stop], rr[start:stop].astype(np.int16), cc[start:stop].astype(np.int16))
            tile_sets[subset] = set(np.unique(tile[start:stop]).tolist())
            start = stop
    else:
        if protocol == "tile_group":
            perm = rng.permutation(len(GR))
            n_val = max(1, int(round(0.2 * len(GR))))
            n_test = max(1, int(round(0.2 * len(GR))))
            tile_sets = {"validation": set(perm[:n_val].tolist()),
                         "test": set(perm[n_val:n_val + n_test].tolist()),
                         "train": set(perm[n_val + n_test:].tolist())}
        else:
            block_coords = np.stack([GR // block_tiles, GC // block_tiles], axis=1)
            unique_blocks = np.unique(block_coords, axis=0)
            n_val = max(1, int(round(0.2 * len(unique_blocks))))
            n_test = max(1, int(round(0.2 * len(unique_blocks))))
            if protocol == "spatial_block":
                unique_blocks = unique_blocks[rng.permutation(len(unique_blocks))]
                val_blocks, test_blocks = unique_blocks[:n_val], unique_blocks[n_val:n_val+n_test]
                train_blocks = unique_blocks[n_val+n_test:]
            elif protocol == "covariate_shift":
                if tile_score is None:
                    raise ValueError("covariate_shift requires tile_score")
                scores = np.array([np.mean(tile_score[np.all(block_coords == b, axis=1)]) for b in unique_blocks])
                ordered = unique_blocks[np.argsort(scores)]
                test_blocks = ordered[-n_test:]
                remaining = ordered[:-n_test].copy()
                remaining = remaining[rng.permutation(len(remaining))]
                val_blocks, train_blocks = remaining[:n_val], remaining[n_val:]
            else:
                raise ValueError(protocol)
            for subset, blocks in (("train", train_blocks), ("validation", val_blocks), ("test", test_blocks)):
                keys = {tuple(x) for x in blocks.tolist()}
                tile_sets[subset] = set(np.flatnonzero([tuple(x) in keys for x in block_coords]).tolist())
        for subset in ("train", "validation", "test"):
            ids = np.asarray(sorted(tile_sets[subset]), dtype=int)
            if len(ids) == 0:
                raise RuntimeError(f"Empty subset {subset} for {protocol}")
            result[subset] = _sample_from_tiles(ids, sizes[subset], rng)
    if protocol != "random_pixel":
        for a, b in (("train", "validation"), ("train", "test"), ("validation", "test")):
            if tile_sets[a] & tile_sets[b]:
                raise RuntimeError(f"Tile leakage: {protocol} {a} {b}")
    return result, tile_sets


def extract_x(Xcube, split):
    return {s: Xcube[t, :, r, c].astype(np.float64) for s, (t, r, c) in split.items()}


def independent_column_permutation(xs, seed):
    rng = np.random.default_rng(seed)
    out = {}
    for subset, X in xs.items():
        Z = np.empty_like(X)
        for j in range(X.shape[1]):
            Z[:, j] = X[rng.permutation(len(X)), j]
        out[subset] = Z
    return out


def clean_response(mechanism, X, cfg):
    w = np.asarray(cfg["true_weights"], dtype=np.float64)
    eta = X @ w
    if mechanism == "linear":
        return eta
    if mechanism == "monotonic_logistic":
        return expit((eta - cfg["logistic_intercept"]) / cfg["logistic_scale"])
    if mechanism == "nonlinear_additive":
        return (X ** np.asarray(cfg["additive_powers"])) @ w
    if mechanism == "interaction":
        extra = np.stack([X[:, i] * X[:, j] for i, j in cfg["interaction_columns"]], axis=1)
        return eta + extra @ np.asarray(cfg["interaction_coefficients"], dtype=np.float64)
    if mechanism == "noncompensatory_min":
        return 0.5 * eta + 0.5 * np.minimum(X[:, 0], X[:, 8])
    raise ValueError(mechanism)


def generate_response(xs, mechanism, noise_ratio, response_seed, cfg, discretization_classes=0):
    clean = {s: clean_response(mechanism, X, cfg) for s, X in xs.items()}
    noise_sd = float(noise_ratio * np.std(clean["train"]))
    rng = np.random.default_rng(response_seed)
    noise = {s: rng.normal(size=len(clean[s])) for s in ("train", "validation", "test")}
    ys = {s: clean[s] + noise_sd * noise[s] for s in clean}
    thresholds = []
    if discretization_classes:
        k = discretization_classes
        thresholds = np.quantile(ys["train"], np.arange(1, k) / k).tolist()
        for s in ys:
            ys[s] = np.searchsorted(thresholds, ys[s], side="right").astype(np.float64) / (k - 1)
    info = {"noise_sd": noise_sd, "noise_ratio": noise_ratio, "response_seed": response_seed,
            "discretization_classes": discretization_classes,
            "discretization_thresholds": thresholds,
            "clean_train_mean": float(np.mean(clean["train"])),
            "clean_train_sd": float(np.std(clean["train"]))}
    return ys, clean, info


def _fit_constrained(X, y, mechanism, seed, cfg, w_init=None, ftol=None):
    w_true = np.asarray(cfg["true_weights"], dtype=np.float64)
    n_w = len(w_true)
    rng = np.random.default_rng(seed)
    w0 = (0.5 * np.full(n_w, 1 / n_w) + 0.5 * rng.dirichlet(np.full(n_w, 2.0))) if w_init is None else np.asarray(w_init, dtype=np.float64).copy()
    if not np.isfinite(w0).all() or np.any(w0 < 0) or not np.isclose(w0.sum(), 1.0):
        raise ValueError("w_init must be finite, non-negative, and sum to one")
    if mechanism == "nonlinear_additive":
        A = X ** np.asarray(cfg["additive_powers"])
    else:
        A = X.copy()
    if mechanism == "interaction":
        B = np.stack([X[:, i] * X[:, j] for i, j in cfg["interaction_columns"]], axis=1)
        k_extra = B.shape[1]
    else:
        B = np.empty((len(X), 0))
        k_extra = 0
    offset = 0.5 * np.minimum(X[:, 0], X[:, 8]) if mechanism == "noncompensatory_min" else np.zeros(len(X))
    if mechanism == "noncompensatory_min":
        A = 0.5 * A

    if mechanism == "monotonic_logistic":
        x0 = np.concatenate([w0, [cfg["logistic_intercept"], np.log(cfg["logistic_scale"])]])
        def objective(p):
            w, b, log_scale = p[:n_w], p[n_w], p[n_w+1]
            scale = np.exp(log_scale)
            z = (A @ w - b) / scale
            pred = expit(z)
            r = pred - y
            common = 2 * r * pred * (1 - pred) / len(y)
            grad = np.empty(n_w + 2)
            grad[:n_w] = A.T @ (common / scale)
            grad[n_w] = -np.sum(common / scale)
            grad[n_w+1] = -np.sum(common * z)
            return float(np.mean(r ** 2)), grad
        bounds = [(0.0, 1.0)] * n_w + [(-1.0, 2.0), (np.log(0.005), np.log(2.0))]
        eq_jac = np.concatenate([np.ones(n_w), np.zeros(2)])
    else:
        base = offset + (B @ np.zeros(k_extra) if k_extra else 0.0)
        b0 = float(np.mean(y - A @ w0 - base))
        x0 = np.concatenate([w0, np.zeros(k_extra), [b0]])
        def objective(p):
            w = p[:n_w]
            gamma = p[n_w:n_w+k_extra]
            b = p[-1]
            pred = A @ w + offset + (B @ gamma if k_extra else 0.0) + b
            r = pred - y
            pieces = [2 * A.T @ r / len(y)]
            if k_extra:
                pieces.append(2 * B.T @ r / len(y))
            pieces.append(np.array([2 * r.mean()]))
            return float(np.mean(r ** 2)), np.concatenate(pieces)
        bounds = [(0.0, 1.0)] * n_w + [(-5.0, 5.0)] * k_extra + [(None, None)]
        eq_jac = np.concatenate([np.ones(n_w), np.zeros(k_extra + 1)])
    constraint = {"type": "eq", "fun": lambda p: np.sum(p[:n_w]) - 1.0, "jac": lambda p: eq_jac}
    result = minimize(objective, x0, method="SLSQP", jac=True, bounds=bounds, constraints=[constraint],
                      options={"maxiter": cfg["models"]["constrained"]["max_iter"], "ftol": cfg["models"]["constrained"]["ftol"] if ftol is None else ftol})
    return {"weights": result.x[:n_w], "gamma": result.x[n_w:n_w+k_extra], "intercept": float(result.x[-1]) if mechanism != "monotonic_logistic" else float(result.x[n_w]),
            "scale": None if mechanism != "monotonic_logistic" else float(np.exp(result.x[-1])),
            "success": bool(result.success), "iterations": int(result.nit), "message": str(result.message),
            "training_loss": float(result.fun)}


def fit_model(model_name, X, y, mechanism, seed, cfg):
    state = {"kind": model_name, "cfg": cfg}
    if model_name == "Ridge":
        state["scaler"] = StandardScaler().fit(X)
        state["model"] = Ridge(alpha=cfg["models"]["ridge"]["alpha"], fit_intercept=True)
        fit_X = state["scaler"].transform(X)
    elif model_name == "ElasticNet":
        state["scaler"] = StandardScaler().fit(X)
        state["model"] = ElasticNet(**cfg["models"]["elastic_net"], random_state=seed)
        fit_X = state["scaler"].transform(X)
    elif model_name == "GAM":
        state["transformer"] = SplineTransformer(n_knots=cfg["models"]["gam"]["n_knots"],
                                                   degree=cfg["models"]["gam"]["degree"], include_bias=False,
                                                   extrapolation="linear", sparse_output=False).fit(X)
        state["model"] = Ridge(alpha=cfg["models"]["gam"]["ridge_alpha"], fit_intercept=True)
        fit_X = state["transformer"].transform(X)
    elif model_name == "BP":
        state["scaler"] = StandardScaler().fit(X)
        bp_cfg = dict(cfg["models"]["bp"])
        bp_cfg["hidden_layer_sizes"] = tuple(bp_cfg["hidden_layer_sizes"])
        state["model"] = MLPRegressor(random_state=seed, **bp_cfg)
        fit_X = state["scaler"].transform(X)
    elif model_name == "RandomForest":
        state["model"] = RandomForestRegressor(random_state=seed, **cfg["models"]["random_forest"])
        fit_X = X
    elif model_name == "Constrained":
        state["params"] = _fit_constrained(X, y, mechanism, seed, cfg)
        state["mechanism"] = mechanism
        state["success"] = state["params"]["success"]
        state["iterations"] = state["params"]["iterations"]
        state["warning"] = state["params"]["message"]
        return state
    else:
        raise ValueError(model_name)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        state["model"].fit(fit_X, y)
    state["success"] = True
    iterations = getattr(state["model"], "n_iter_", None)
    if iterations is None:
        iterations = getattr(state["model"], "n_estimators", 1)
    state["iterations"] = int(iterations)
    state["warning"] = " | ".join(str(w.message) for w in caught)
    return state


def predict_model(state, X):
    kind = state["kind"]
    if kind in ("Ridge", "ElasticNet"):
        return state["model"].predict(state["scaler"].transform(X))
    if kind == "GAM":
        return state["model"].predict(state["transformer"].transform(X))
    if kind == "BP":
        return state["model"].predict(state["scaler"].transform(X))
    if kind == "RandomForest":
        return state["model"].predict(X)
    if kind == "Constrained":
        p = state["params"]
        mechanism = state["mechanism"]
        A = X ** np.asarray(state["cfg"]["additive_powers"]) if mechanism == "nonlinear_additive" else X
        if mechanism == "monotonic_logistic":
            return expit((A @ p["weights"] - p["intercept"]) / p["scale"])
        offset = 0.5 * np.minimum(X[:, 0], X[:, 8]) if mechanism == "noncompensatory_min" else 0.0
        if mechanism == "noncompensatory_min":
            A = 0.5 * A
        B = np.stack([X[:, i] * X[:, j] for i, j in state["cfg"]["interaction_columns"]], axis=1) if mechanism == "interaction" else np.empty((len(X), 0))
        return A @ p["weights"] + offset + (B @ p["gamma"] if p["gamma"].size else 0.0) + p["intercept"]
    raise ValueError(kind)


def compute_diagnostics(state, Xtest, ytest, cfg, seed):
    kind = state["kind"]
    model = state.get("model")
    rng = np.random.default_rng(cfg["explanation"]["seed"])
    n = min(cfg["explanation"]["test_subsample"], len(Xtest))
    idx = rng.choice(len(Xtest), size=n, replace=False)
    Xe, ye = Xtest[idx], ytest[idx]
    if kind in ("Ridge", "ElasticNet"):
        beta = model.coef_ / state["scaler"].scale_
        return {"raw_linear_coefficient": beta}
    if kind == "GAM":
        Z = state["transformer"].transform(Xe)
        names = state["transformer"].get_feature_names_out()
        values = np.zeros(Xtest.shape[1])
        for j in range(len(values)):
            mask = np.array([name.startswith(f"x{j}_") for name in names])
            values[j] = np.std(Z[:, mask] @ model.coef_[mask])
        return {"additive_component_sd": values}
    if kind == "RandomForest":
        perm = permutation_importance(model, Xe, ye, scoring="neg_root_mean_squared_error",
                                      n_repeats=cfg["explanation"]["permutation_repeats"], random_state=seed)
        return {"impurity_decrease": model.feature_importances_, "permutation_rmse_increase": perm.importances_mean}
    if kind == "BP":
        scaler = state["scaler"]
        Z = scaler.transform(Xe)
        activations = []
        a = Z
        for W, b in zip(model.coefs_[:-1], model.intercepts_[:-1]):
            a = np.tanh(a @ W + b)
            activations.append(a)
        delta = np.broadcast_to(model.coefs_[-1].ravel(), (len(Z), model.coefs_[-1].shape[0])).copy()
        for layer in range(len(activations) - 1, -1, -1):
            delta *= (1 - activations[layer] ** 2)
            if layer == 0:
                grad_z = delta @ model.coefs_[0].T
            else:
                delta = delta @ model.coefs_[layer].T
        grad_raw = grad_z / scaler.scale_[None, :]
        perm = permutation_importance(model, Z, ye, scoring="neg_root_mean_squared_error",
                                      n_repeats=cfg["explanation"]["permutation_repeats"], random_state=seed)
        return {"input_connection_strength": np.mean(np.abs(model.coefs_[0]), axis=1),
                "mean_abs_gradient": np.mean(np.abs(grad_raw), axis=0),
                "permutation_rmse_increase": perm.importances_mean}
    if kind == "Constrained":
        return {"explicit_structured_weight": state["params"]["weights"]}
    raise ValueError(kind)


def direct_coefficient_rmse(model_name, mechanism, values, w):
    allowed = (model_name in ("Ridge", "ElasticNet") and mechanism == "linear") or \
              (model_name == "Constrained" and mechanism in ("linear", "monotonic_logistic", "nonlinear_additive", "interaction", "noncompensatory_min"))
    return float(np.sqrt(np.mean((values - w) ** 2))) if allowed else np.nan


def fit_and_evaluate(model_name, xs, ys, clean, mechanism, seed, cfg):
    start = time.time()
    state = fit_model(model_name, xs["train"], ys["train"], mechanism, seed, cfg)
    fit_seconds = time.time() - start
    pred_test = predict_model(state, xs["test"])
    pred_val = predict_model(state, xs["validation"])
    clean_rmse = float(np.sqrt(mean_squared_error(clean["test"], pred_test)))
    diagnostics = compute_diagnostics(state, xs["test"], ys["test"], cfg, seed)
    base = {"model": model_name, "fit_seconds": fit_seconds, **regression_metrics(ys["test"], pred_test),
            "validation_rmse": float(np.sqrt(mean_squared_error(ys["validation"], pred_val))),
            "validation_r2": float(r2_score(ys["validation"], pred_val)),
            "clean_function_rmse": clean_rmse,
            "optimizer_success": state["success"], "model_iterations": state["iterations"],
            "convergence_warning": state["warning"],
            "converged_without_iteration_warning": "Maximum iterations" not in state["warning"]}
    return state, pred_test, diagnostics, base
