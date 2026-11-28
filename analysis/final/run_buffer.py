# -*- coding: utf-8 -*-
"""Frozen spatial-buffer sensitivity; no original outputs are overwritten."""
from __future__ import annotations
import json, sys, time, argparse
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import mean_squared_error, r2_score

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parent
ROOT = ANALYSIS.parent
EXTENDED = ANALYSIS / 'extended'
sys.path.insert(0, str(EXTENDED))
sys.path.insert(0, str(ROOT / 'analysis/baseline'))
from experiment_lib import (P, MECHANISM_SCOPES, alignment_metrics, clean_response,
    compute_diagnostics, direct_coefficient_rmse, extract_x, fit_model, generate_response,
    make_splits, positive_normalize, predict_model, regression_metrics, _sample_from_tiles)
from lib import fit_constrained_multistart, estimand_metrics

T0 = time.time()
CFG = json.loads((ROOT / 'analysis/baseline/baseline_config.json').read_text(encoding='utf-8'))
parser = argparse.ArgumentParser(description='Run the frozen spatial-buffer experiment.')
parser.add_argument('--data', required=True, type=Path, help='Path to the separately supplied common_domain.npz.')
args = parser.parse_args()
DATA = args.data.resolve()
if not DATA.is_file():
    parser.error(f'Common-domain array not found: {DATA}')
W = np.asarray(CFG['true_weights'], dtype=float)
CHANNELS = CFG['channels']
MODELS = ['Ridge', 'ElasticNet', 'GAM', 'BP', 'RandomForest', 'Constrained']
BUFFERS = [1, 2, 4]
results, vectors, fit_records, split_diagnostics = [], [], [], []

with np.load(DATA, allow_pickle=False) as data:
    GR, GC, Xcube = data['GR'], data['GC'], data['X']
    tile_score = np.mean(Xcube[:, 0], axis=(1, 2), dtype=np.float64)

    # Tile-level distance-lag correlation, including all channels and PC1.
    tile_means = np.mean(Xcube, axis=(2, 3), dtype=np.float64)
    Z = (tile_means - tile_means.mean(axis=0)) / tile_means.std(axis=0, ddof=0)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    pc1 = U[:, 0] * S[0]
    if np.corrcoef(pc1, tile_means[:, 0])[0, 1] < 0:
        pc1 = -pc1
    autocorrelation = []
    ii, jj = np.triu_indices(len(GR), k=1)
    lag = np.maximum(np.abs(GR[ii] - GR[jj]), np.abs(GC[ii] - GC[jj]))
    for distance in range(1, 9):
        mask = lag == distance
        for label, values in [('PC1', pc1)] + list(zip(CHANNELS, tile_means.T)):
            a, b = values[ii[mask]], values[jj[mask]]
            corr = float(np.corrcoef(a, b)[0, 1]) if len(a) > 2 and np.std(a) > 0 and np.std(b) > 0 else np.nan
            autocorrelation.append({'variable': label, 'chebyshev_tile_distance': distance,
                                    'n_tile_pairs': int(mask.sum()), 'pair_pearson_r': corr})
    pd.DataFrame(autocorrelation).to_csv(HERE / 'spatial_distance_correlation.csv', index=False, encoding='utf-8-sig')

    for rep in range(5):
        split_seed, response_seed = 20270001 + rep, 20280001 + rep
        base_split, base_tiles = make_splits(GR, GC, 'spatial_block', CFG['core']['sample_sizes'],
                                             split_seed, CFG['core']['spatial_block_tiles'], tile_score)
        base_xs = extract_x(Xcube, base_split)
        heldout = np.asarray(sorted(base_tiles['validation'] | base_tiles['test']), dtype=int)
        all_train = np.asarray(sorted(base_tiles['train']), dtype=int)
        for buffer_tiles in [0] + BUFFERS:
            if buffer_tiles == 0:
                retained = all_train
            else:
                d = np.maximum(np.abs(GR[all_train, None] - GR[heldout][None, :]),
                               np.abs(GC[all_train, None] - GC[heldout][None, :]))
                retained = all_train[np.min(d, axis=1) > buffer_tiles]
            if len(retained) == 0:
                raise RuntimeError(f'No training tiles remain: rep={rep}, buffer={buffer_tiles}')
            for subset, ids in [('train', retained),
                                ('validation', np.asarray(sorted(base_tiles['validation']))),
                                ('test', np.asarray(sorted(base_tiles['test'])))]:
                split_diagnostics.append({'repeat': rep, 'split_seed': split_seed,
                    'buffer_tiles': buffer_tiles, 'subset': subset, 'n_tiles': int(len(ids)),
                    'retained_fraction_of_original_train': float(len(ids) / len(all_train)) if subset == 'train' else np.nan})
            for test_subset in ['validation', 'test']:
                test_ids = np.asarray(sorted(base_tiles[test_subset]), dtype=int)
                distances = P * np.maximum(np.abs(GR[test_ids, None] - GR[retained][None, :]),
                                           np.abs(GC[test_ids, None] - GC[retained][None, :]))
                nearest = np.min(distances, axis=1)
                split_diagnostics.append({'repeat': rep, 'split_seed': split_seed,
                    'buffer_tiles': buffer_tiles, 'subset': f'{test_subset}_to_train_nearest',
                    'n_tiles': int(len(test_ids)), 'distance_units': 'nominal_grid_pixels_at_tile_centres',
                    'minimum_distance': float(nearest.min()), 'median_distance': float(np.median(nearest)),
                    'maximum_distance': float(nearest.max()),
                    'retained_fraction_of_original_train': float(len(retained) / len(all_train))})
        pd.DataFrame(split_diagnostics).to_csv(HERE / 'buffer_split_diagnostics.csv', index=False, encoding='utf-8-sig')

        for buffer_tiles in BUFFERS:
            # Reconstruct retained training indices from the frozen rule.
            d = np.maximum(np.abs(GR[all_train, None] - GR[heldout][None, :]),
                           np.abs(GC[all_train, None] - GC[heldout][None, :]))
            retained = all_train[np.min(d, axis=1) > buffer_tiles]
            rng = np.random.default_rng(split_seed + 7919 + buffer_tiles)
            train_tuple = _sample_from_tiles(retained, CFG['core']['sample_sizes']['train'], rng)
            split = {'train': train_tuple, 'validation': base_split['validation'], 'test': base_split['test']}
            xs = extract_x(Xcube, split)
            for mechanism in CFG['mechanisms']:
                # Freeze response scale at buffer 0 while retaining the original noise sequence.
                base_ys, base_clean, base_info = generate_response(base_xs, mechanism,
                    CFG['core']['noise_ratio'], response_seed, CFG)
                clean = {s: clean_response(mechanism, X, CFG) for s, X in xs.items()}
                rng_response = np.random.default_rng(response_seed)
                noise = {s: rng_response.normal(size=len(clean[s])) for s in ('train', 'validation', 'test')}
                noise_sd = base_info['noise_sd']
                ys = {s: clean[s] + noise_sd * noise[s] for s in clean}
                assert np.array_equal(ys['validation'], base_ys['validation'])
                assert np.array_equal(ys['test'], base_ys['test'])
                print(f'BUFFER repeat={rep} buffer={buffer_tiles} mechanism={mechanism} train_tiles={len(retained)}', flush=True)
                for model in MODELS:
                    start = time.time()
                    state = fit_constrained_multistart(xs['train'], ys['train'], mechanism, 101, CFG) if model == 'Constrained' else fit_model(model, xs['train'], ys['train'], mechanism, 101, CFG)
                    fit_seconds = time.time() - start
                    pred = predict_model(state, xs['test'])
                    pval = predict_model(state, xs['validation'])
                    base = {'model': model, 'fit_seconds': fit_seconds, **regression_metrics(ys['test'], pred),
                        'validation_rmse': float(np.sqrt(mean_squared_error(ys['validation'], pval))),
                        'validation_r2': float(r2_score(ys['validation'], pval)),
                        'clean_function_rmse': float(np.sqrt(mean_squared_error(clean['test'], pred))),
                        'optimizer_success': state['success'], 'model_iterations': state['iterations'],
                        'convergence_warning': state['warning']}
                    fr = {'repeat': rep, 'split_seed': split_seed, 'response_seed': response_seed,
                          'buffer_tiles': buffer_tiles, 'n_original_train_tiles': len(all_train),
                          'n_retained_train_tiles': len(retained), 'mechanism': mechanism,
                          'protocol': 'spatial_block', 'model': model, **base}
                    if model == 'Constrained':
                        fr.update({'selected_start': state['selected_start'],
                                   'n_successful_starts': state['n_successful_starts'],
                                   'starts': json.dumps(state['multistart'], ensure_ascii=False)})
                    fit_records.append(fr)
                    diagnostics = compute_diagnostics(state, xs['test'], ys['test'], CFG, 101)
                    for diagnostic, values in diagnostics.items():
                        q = positive_normalize(values)
                        row = {'repeat': rep, 'split_seed': split_seed, 'response_seed': response_seed,
                               'model_seed': 101, 'buffer_tiles': buffer_tiles,
                               'n_original_train_tiles': len(all_train), 'n_retained_train_tiles': len(retained),
                               'mechanism': mechanism, 'protocol': 'spatial_block', **base,
                               'diagnostic': diagnostic, 'alignment_scope': MECHANISM_SCOPES[mechanism],
                               **alignment_metrics(q, W), **estimand_metrics(values, W),
                               'direct_coefficient_rmse': direct_coefficient_rmse(model, mechanism, values, W),
                               'noise_sd': noise_sd, 'n_train': len(xs['train'])}
                        results.append(row)
                        for j, channel in enumerate(CHANNELS):
                            vectors.append({'repeat': rep, 'buffer_tiles': buffer_tiles,
                                'mechanism': mechanism, 'protocol': 'spatial_block', 'model': model,
                                'diagnostic': diagnostic, 'channel': channel, 'true_weight': W[j],
                                'diagnostic_value': float(values[j]), 'normalized_value': float(q[j])})
                    pd.DataFrame(results).to_csv(HERE / 'buffer_results.csv', index=False, encoding='utf-8-sig')
                    pd.DataFrame(fit_records).to_csv(HERE / 'buffer_fit_records.csv', index=False, encoding='utf-8-sig')

pd.DataFrame(vectors).to_csv(HERE / 'buffer_vectors.csv', index=False, encoding='utf-8-sig')
summary = {'status': 'completed', 'elapsed_seconds': time.time() - T0,
           'new_buffer_widths_tiles': BUFFERS, 'independent_replicates': 5,
           'new_fits': len(fit_records), 'new_diagnostic_rows': len(results),
           'new_vector_rows': len(vectors), 'original_results_overwritten': False,
           'test_response_identical_to_buffer_zero': True}
(HERE / 'buffer_run_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(summary, ensure_ascii=False), flush=True)
