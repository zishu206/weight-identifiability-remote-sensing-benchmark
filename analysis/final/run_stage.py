# -*- coding: utf-8 -*-
"""Independent entry points for the frozen empirical-array experiments.

Examples:
  python run_stage.py --stage core --data /secure/common_domain.npz --output-dir ./recomputed_core
  python run_stage.py --stage five-repeat --data /secure/common_domain.npz --output-dir ./recomputed_five
  python run_stage.py --stage stress --data /secure/common_domain.npz --output-dir ./recomputed_stress

Outputs are checkpointed after every fit and never replace the published records.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASELINE = ROOT / "analysis" / "baseline"
EXTENDED = ROOT / "analysis" / "extended"
sys.path.insert(0, str(BASELINE))
sys.path.insert(0, str(EXTENDED))
from experiment_lib import (P, alignment_metrics, clean_response, compute_diagnostics,
    extract_x, fit_model, generate_response, make_splits, predict_model,
    regression_metrics)
from lib import fit_constrained_multistart


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=["core", "five-repeat", "spatial-partitions", "stress", "explanation-repeats"])
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads((BASELINE / "baseline_config.json").read_text(encoding="utf-8"))
    data_path = args.data.resolve()
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    with np.load(data_path, allow_pickle=False) as z:
        data = {k: z[k] for k in z.files}
    data["tile_score"] = np.mean(data["X"][:, 0], axis=(1, 2), dtype=np.float64)
    sizes = cfg["core"]["sample_sizes"]
    models = list({"ridge": "Ridge", "elastic_net": "ElasticNet", "rf": "RandomForest", "bp": "BP", "gam": "GAM", "constrained": "Constrained"}.values())
    model_keys = {v: k for k, v in {"ridge": "Ridge", "elastic_net": "ElasticNet", "rf": "RandomForest", "bp": "BP", "gam": "GAM", "constrained": "Constrained"}.items()}
    primary_by_model = {"Ridge": "raw_coefficients", "ElasticNet": "raw_coefficients", "RandomForest": "permutation_rmse_increase", "BP": "mean_abs_gradient", "GAM": "additive_component_sd", "Constrained": "explicit_structured_weight"}
    rows, vectors = [], []

    def execute(rep, split_seed, response_seed, protocol, mechanism, model_name, model_seed, split, stage, factor=None, level=None):
        started = time.time()
        xs = extract_x(data["X"], split)
        noise_ratio, discretize_levels, independent_columns = 0.1, 0, False
        if stage == "stress":
            noise_ratio = level if factor == "noise" else 0.1
            discretize_levels = int(level) if factor == "discretization" else 0
            independent_columns = factor == "collinearity" and level == "independent_columns"
        ys, clean, info = generate_response(xs, mechanism, noise_ratio, response_seed, cfg, discretize_levels, independent_columns)
        if factor == "sample_size":
            rng = np.random.default_rng(20260517)
            keep = rng.choice(len(ys["train"]), size=int(level), replace=False)
            xs["train"], ys["train"] = xs["train"][keep], ys["train"][keep]
        state = fit_constrained_multistart(xs["train"], ys["train"], mechanism, model_seed, cfg) if model_name == "Constrained" else fit_model(model_name, xs["train"], ys["train"], mechanism, model_seed, cfg)
        pred = predict_model(state, xs["test"])
        primary = primary_by_model[model_name]
        primary_seed = 101 if model_name == "BP" else model_seed
        diagnostics = compute_diagnostics(state, xs["test"], ys["test"], cfg, primary_seed)
        values = state["params"]["weights"] if model_name == "Constrained" else state["model"].coef_ / state["scaler"].scale_ if model_name in ["Ridge", "ElasticNet"] else diagnostics[primary]
        align = alignment_metrics(values, np.asarray(cfg["true_weights"], dtype=float))
        row = {"stage": stage, "repeat": rep, "mechanism": mechanism, "protocol": protocol,
               "model": model_name, "fit_seed": model_seed, "factor": factor, "factor_level": level,
               **regression_metrics(ys["test"], pred), **align, "optimizer_success": bool(state["success"]),
               "fit_seconds": time.time() - started, "n_test": len(ys["test"])}
        if model_name == "Constrained":
            row.update({"training_loss": state["params"]["training_loss"], "iterations": state["params"]["iterations"], "warning": state["warning"]})
        rows.append(row)
        vectors.append({"repeat": rep, "mechanism": mechanism, "protocol": protocol, "model": model_name,
                        "fit_seed": model_seed, "factor": factor, "factor_level": level,
                        "direct_or_primary_vector": np.asarray(values, dtype=float).tolist()})
        pd.DataFrame(rows).to_csv(out / f"{stage}_results.csv", index=False, encoding="utf-8-sig")
        (out / f"{stage}_vectors.json").write_text(json.dumps(vectors, ensure_ascii=False), encoding="utf-8")
        print(f"{stage} rep={rep} mechanism={mechanism} protocol={protocol} model={model_name}", flush=True)

    if args.stage in ["core", "five-repeat"]:
        repeats = [0] if args.stage == "core" else list(range(5))
        for rep in repeats:
            split_seed, response_seed = 20270001 + rep, 20280001 + rep
            for protocol in cfg["core"]["protocols"]:
                split, _ = make_splits(data["GR"], data["GC"], protocol, sizes, split_seed, cfg["core"]["spatial_block_tiles"], data["tile_score"])
                for mechanism in cfg["mechanisms"]:
                    for model_name in models:
                        for model_seed in (cfg["core"]["model_seeds"] if args.stage == "core" else [101]):
                            execute(rep, split_seed, response_seed, protocol, mechanism, model_name, model_seed, split, args.stage)
    elif args.stage == "spatial-partitions":
        for rep, partition_seed in enumerate(cfg["spatial_replication"]["partition_seeds"]):
            split, _ = make_splits(data["GR"], data["GC"], "spatial_block", sizes, partition_seed, cfg["core"]["spatial_block_tiles"], data["tile_score"])
            for mechanism in cfg["mechanisms"]:
                for model_name in models:
                    execute(rep, partition_seed, 20280001, "spatial_block", mechanism, model_name, 101, split, args.stage)
    elif args.stage == "stress":
        for factor, levels in [("noise", cfg["noise"]["levels"]), ("sample_size", cfg["sample_size"]["levels"]), ("discretization", cfg["discretization"]["levels"]), ("collinearity", ["empirical", "independent_columns"])]:
            for protocol in (["random_pixel"] if factor == "collinearity" else ["random_pixel", "spatial_block"]):
                split, _ = make_splits(data["GR"], data["GC"], protocol, sizes, 20270001, cfg["core"]["spatial_block_tiles"], data["tile_score"])
                for level in levels:
                    for model_name in models:
                        execute(0, 20270001, 20280001, protocol, "linear", model_name, 101, split, args.stage, factor, level)
    else:
        split, _ = make_splits(data["GR"], data["GC"], "random_pixel", sizes, 20270001, cfg["core"]["spatial_block_tiles"], data["tile_score"])
        xs = extract_x(data["X"], split)
        for mechanism in ["interaction", "noncompensatory_min"]:
            ys, _, _ = generate_response(xs, mechanism, cfg["core"]["noise_ratio"], 20280001, cfg)
            for model_name in models:
                state = fit_constrained_multistart(xs["train"], ys["train"], mechanism, 101, cfg) if model_name == "Constrained" else fit_model(model_name, xs["train"], ys["train"], mechanism, 101, cfg)
                for explanation_repeat, explanation_seed in enumerate([101, 102, 103, 104, 105]):
                    diag = compute_diagnostics(state, xs["test"], ys["test"], cfg, explanation_seed)
                    row = {"stage": args.stage, "mechanism": mechanism, "model": model_name,
                           "fit_seed": 101, "explanation_repeat": explanation_repeat, "explanation_seed": explanation_seed,
                           "primary_vector": diag[primary_by_model[model_name]].tolist()}
                    rows.append(row)
                    pd.DataFrame(rows).to_json(out / f"{args.stage}_results.json", orient="records", force_ascii=False, indent=2)
    manifest = {"stage": args.stage, "input_data_sha256": sha256(data_path),
                "configuration_sha256": sha256(BASELINE / "baseline_config.json"),
                "row_count": len(rows), "record_sha256": sha256(out / f"{args.stage}_results.csv") if (out / f"{args.stage}_results.csv").exists() else sha256(out / f"{args.stage}_results.json")}
    (out / "run_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False))


if __name__ == "__main__":
    main()
