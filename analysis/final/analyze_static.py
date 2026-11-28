# -*- coding: utf-8 -*-
"""Final interval, baseline, decomposition and analysis-population calculations."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parent
ROOT = ANALYSIS.parent
EXTENDED = ANALYSIS / 'extended'
FULL = ROOT / 'analysis/baseline'
CFG = json.loads((FULL / 'baseline_config.json').read_text(encoding='utf-8'))
W = np.asarray(CFG['true_weights'], dtype=float)
UNIFORM = np.full(len(W), 1 / len(W))
UNIFORM_RMSE = float(np.sqrt(np.mean((UNIFORM - W) ** 2)))
ZERO_RMSE = float(np.sqrt(np.mean(W ** 2)))
PRIMARY = {'Ridge': 'raw_linear_coefficient', 'ElasticNet': 'raw_linear_coefficient',
           'GAM': 'additive_component_sd', 'BP': 'mean_abs_gradient',
           'RandomForest': 'permutation_rmse_increase', 'Constrained': 'explicit_structured_weight'}
res = pd.read_csv(EXTENDED / 'recovery_results.csv')
vec = pd.read_csv(EXTENDED / 'recovery_vectors.csv')
fits = pd.read_csv(EXTENDED / 'recovery_fit_records.csv')
ex = pd.read_csv(EXTENDED / 'explanation_stability.csv')
core = pd.read_csv(FULL / 'baseline_core_results.csv')
pert = pd.read_csv(FULL / 'baseline_perturbation_results.csv')
rng = np.random.default_rng(20300001)

def boot_median(x):
    x = np.asarray(x, dtype=float)
    draws = rng.choice(x, size=(10000, len(x)), replace=True)
    return tuple(np.percentile(np.median(draws, axis=1), [2.5, 97.5]))

def cosine(a, b):
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))

uncertainty, decomposition, per_fit = [], [], []
direct = res[res.direct_coefficient_rmse.notna()].copy()
for key, g in direct.groupby(['mechanism', 'protocol', 'model', 'diagnostic'], sort=True):
    mech, prot, model, diagnostic = key
    x = g.sort_values('repeat').direct_coefficient_rmse.to_numpy(float)
    assert len(x) == 5
    lo, hi = boot_median(x)
    uncertainty.append({'mechanism': mech, 'protocol': prot, 'model': model, 'diagnostic': diagnostic,
        'n_independent_replicates': 5, 'direct_rmse_median': np.median(x), 'direct_rmse_min': x.min(),
        'direct_rmse_max': x.max(), 'bootstrap_95ci_median_low': lo, 'bootstrap_95ci_median_high': hi,
        'uniform_weight_rmse': UNIFORM_RMSE, 'zero_vector_rmse': ZERO_RMSE,
        'nrmse_uniform_median': np.median(x / UNIFORM_RMSE),
        'nrmse_zero_median': np.median(x / ZERO_RMSE),
        'uniform_relative_skill_median': 1 - np.median(x / UNIFORM_RMSE)})
    gv = vec[(vec.mechanism == mech) & (vec.protocol == prot) & (vec.model == model) & (vec.diagnostic == diagnostic)]
    estimates = []
    for rep in range(5):
        r = gv[gv.repeat == rep].set_index('channel').loc[CFG['channels']]
        estimate = r.diagnostic_value.to_numpy(float)
        estimates.append(estimate)
        rmse = float(np.sqrt(np.mean((estimate - W) ** 2)))
        per_fit.append({'mechanism': mech, 'protocol': prot, 'model': model, 'diagnostic': diagnostic,
            'repeat': rep, 'direct_rmse': rmse, 'nrmse_uniform': rmse / UNIFORM_RMSE,
            'nrmse_zero': rmse / ZERO_RMSE, 'uniform_relative_skill': 1 - rmse / UNIFORM_RMSE,
            'signed_cosine': cosine(estimate, W), 'spearman_rho': spearmanr(estimate, W).statistic})
    E = np.asarray(estimates)
    bias_mse = float(np.mean((E.mean(axis=0) - W) ** 2))
    variance_mse = float(np.mean(E.var(axis=0, ddof=0)))
    total_mse = float(np.mean((E - W) ** 2))
    assert np.isclose(total_mse, bias_mse + variance_mse, rtol=1e-10, atol=1e-14)
    decomposition.append({'mechanism': mech, 'protocol': prot, 'model': model, 'diagnostic': diagnostic,
        'n_independent_replicates': 5, 'total_mse': total_mse, 'bias_mse': bias_mse,
        'variance_mse': variance_mse, 'bias_fraction': bias_mse / total_mse,
        'mean_absolute_channel_bias': float(np.mean(np.abs(E.mean(axis=0) - W))),
        'max_absolute_channel_bias': float(np.max(np.abs(E.mean(axis=0) - W)))})
unc = pd.DataFrame(uncertainty)
unc.to_csv(HERE / 'recovery_uncertainty.csv', index=False, encoding='utf-8-sig')
pd.DataFrame(decomposition).to_csv(HERE / 'bias_variance.csv', index=False, encoding='utf-8-sig')
pd.DataFrame(per_fit).to_csv(HERE / 'recovery_per_fit_relative_metrics.csv', index=False, encoding='utf-8-sig')

paired = []
lin = direct[direct.mechanism == 'linear']
for protocol in sorted(lin.protocol.unique()):
    p = lin[lin.protocol == protocol].pivot(index='repeat', columns='model', values='direct_coefficient_rmse')
    for a, b in [('Ridge', 'Constrained'), ('ElasticNet', 'Constrained'), ('Ridge', 'ElasticNet')]:
        d = (p[a] - p[b]).to_numpy(float)
        lo, hi = boot_median(d)
        dz = float(np.mean(d) / np.std(d, ddof=1)) if np.std(d, ddof=1) > 0 else np.nan
        paired.append({'mechanism': 'linear', 'protocol': protocol, 'model_a': a, 'model_b': b,
            'difference_definition': 'model_a_RMSE_minus_model_b_RMSE', 'n_pairs': 5,
            'paired_median_difference': np.median(d), 'paired_mean_difference': np.mean(d),
            'paired_sd': np.std(d, ddof=1), 'bootstrap_95ci_median_difference_low': lo,
            'bootstrap_95ci_median_difference_high': hi, 'paired_cohen_dz': dz,
            'n_pairs_a_worse_than_b': int(np.sum(d > 0))})
pd.DataFrame(paired).to_csv(HERE / 'paired_model_comparisons.csv', index=False, encoding='utf-8-sig')

across = []
for key, g in res.groupby(['mechanism', 'protocol', 'model']):
    mech, prot, model = key
    d = g[g.diagnostic == PRIMARY[model]].sort_values('repeat')
    if len(d) == 5:
        across.append({'mechanism': mech, 'protocol': prot, 'model': model, 'diagnostic': PRIMARY[model],
                       'across_fit_cosine_sd': d.alignment_cosine.std(ddof=1),
                       'across_fit_cosine_range': d.alignment_cosine.max() - d.alignment_cosine.min()})
across = pd.DataFrame(across)
exs = ex.groupby(['mechanism', 'protocol', 'model', 'diagnostic']).positive_normalized_cosine.std(ddof=1).rename('explanation_only_cosine_sd').reset_index()
varcomp = across.merge(exs, on=['mechanism', 'protocol', 'model', 'diagnostic'], how='left')
varcomp['explanation_to_across_fit_sd_ratio'] = varcomp.explanation_only_cosine_sd / varcomp.across_fit_cosine_sd
varcomp.to_csv(HERE / 'explanation_variance_comparison.csv', index=False, encoding='utf-8-sig')

# Exact analysis-population mapping.
spatial = pert[pert.experiment == 'spatial_fold']
stress = pert[pert.experiment != 'spatial_fold']
buffer_fits_path = HERE / 'buffer_fit_records.csv'
buffer_results_path = HERE / 'buffer_results.csv'
buffer_fit_count = len(pd.read_csv(buffer_fits_path)) if buffer_fits_path.exists() else 0
buffer_result_count = len(pd.read_csv(buffer_results_path)) if buffer_results_path.exists() else 0
population = [
 {'analysis': 'Original three-seed core', 'mechanisms': 'All five', 'protocols': 'Four core protocols', 'models': 'Six', 'experimental_unit': 'One data-response instance; three algorithm seeds', 'n_fits': len(core.drop_duplicates(['mechanism','protocol','seed','model'])), 'n_diagnostic_records': len(core), 'main_outputs': 'Table 2; original branch and shift diagnostics; Figure 3 vectors'},
 {'analysis': 'Five independent split/response repeats', 'mechanisms': 'All five', 'protocols': 'Four core protocols', 'models': 'Six', 'experimental_unit': 'Five split/response repeats; model seed 101', 'n_fits': len(fits), 'n_diagnostic_records': len(res), 'main_outputs': 'Table 1; Figures 2, 4; uncertainty and paired comparisons'},
 {'analysis': 'Explanation-only repeats', 'mechanisms': 'All five', 'protocols': 'Four core protocols', 'models': 'GAM, MLP, random forest', 'experimental_unit': 'Five explanation seeds on repeat-0 fixed fitted models', 'n_fits': 0, 'n_diagnostic_records': len(ex), 'main_outputs': 'Explanation-only SD and variance-source comparison'},
 {'analysis': 'Five repeated spatial partitions', 'mechanisms': 'Linear, monotonic link, nonlinear additive', 'protocols': 'Tile-disjoint blocks', 'models': 'Ridge, MLP, oracle', 'experimental_unit': 'Five spatial partitions', 'n_fits': len(spatial.drop_duplicates(['factor_level','mechanism','protocol','model'])), 'n_diagnostic_records': len(spatial), 'main_outputs': 'Figure 5A'},
 {'analysis': 'Stress experiments', 'mechanisms': 'Linear and nonlinear additive', 'protocols': 'Random pixel and tile-disjoint blocks', 'models': 'Ridge, MLP, oracle', 'experimental_unit': 'Five response/sampling replicates per stress condition', 'n_fits': len(stress.drop_duplicates(['experiment','condition_id','replicate','mechanism','protocol','model'])), 'n_diagnostic_records': len(stress), 'main_outputs': 'Figure 6; Table S4'},
 {'analysis': 'Buffered spatial sensitivity', 'mechanisms': 'All five', 'protocols': 'Tile-disjoint blocks with 1/2/4-tile buffers', 'models': 'Six', 'experimental_unit': 'Same five split/response repeats; buffer 0 reused', 'n_fits': buffer_fit_count, 'n_diagnostic_records': buffer_result_count, 'main_outputs': 'Figure 5D; buffer and distance supplement'}]
pd.DataFrame(population).to_csv(HERE / 'analysis_population_map.csv', index=False, encoding='utf-8-sig')

key = {'uniform_weight_rmse': UNIFORM_RMSE, 'zero_vector_rmse': ZERO_RMSE,
       'n_direct_groups': len(unc), 'nrmse_uniform_median_range': [unc.nrmse_uniform_median.min(), unc.nrmse_uniform_median.max()],
       'bias_fraction_median_range': [pd.DataFrame(decomposition).bias_fraction.min(), pd.DataFrame(decomposition).bias_fraction.max()],
       'explanation_variance_groups': int(varcomp.explanation_only_cosine_sd.notna().sum()),
       'explanation_sd_smaller_than_across_fit_groups': int((varcomp.explanation_only_cosine_sd < varcomp.across_fit_cosine_sd).sum()),
       'explanation_sd_ratio_median': float(varcomp.explanation_to_across_fit_sd_ratio.median()),
       'analysis_population': population}
(HERE / 'static_key_results.json').write_text(json.dumps(key, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(key, ensure_ascii=False), flush=True)
