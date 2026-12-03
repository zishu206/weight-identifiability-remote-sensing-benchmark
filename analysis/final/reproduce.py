# -*- coding: utf-8 -*-
"""Reproduce static products or execute independent authorized-data refit stages.

Capability 1 (default): verify and regenerate static tables/figures from records.
Capability 2: --stage buffer refits the saved buffer design with authorized inputs.
Capability 3: --stage core/five-repeat/spatial-partitions/stress/explanation-repeats
              writes a new full refit to --output-dir without replacing records.
"""
from pathlib import Path
import argparse
import subprocess
import sys

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--refit', action='store_true', help='Backward-compatible buffer refit; requires --data.')
parser.add_argument('--stage', default='records', choices=['records','buffer','core','five-repeat','spatial-partitions','stress','explanation-repeats','simplex','target','support','all-followups'])
parser.add_argument('--data', type=Path, help='Path to separately supplied authorized common_domain.npz.')
parser.add_argument('--output-dir', help='Required for full-refit stages; must not be the static record directory.')
parser.add_argument('--skip-plots', action='store_true')
parser.add_argument('--smoke-test', action='store_true', help='Run deterministic synthetic end-to-end test; no EO input is used.')
args = parser.parse_args()

if args.smoke_test:
    subprocess.run([sys.executable, str(HERE/'smoke_test.py')], cwd=str(HERE), check=True)
    sys.exit(0)
if args.refit:
    args.stage = 'buffer'
if args.stage == 'buffer':
    if args.data is None:
        parser.error('Buffer refit requires --data')
    subprocess.run([sys.executable, str(HERE/'run_buffer.py'), '--data', str(args.data.resolve())], cwd=str(HERE), check=True)
elif args.stage in ['core','five-repeat','spatial-partitions','stress','explanation-repeats']:
    if args.data is None or args.output_dir is None:
        parser.error('Full refit requires --data and --output-dir')
    subprocess.run([sys.executable, str(HERE/'run_stage.py'), '--stage', args.stage,
                    '--data', str(args.data.resolve()), '--output-dir', str(args.output_dir)], cwd=str(HERE), check=True)
elif args.stage in ['simplex','target','support','all-followups']:
    if args.data is None:
        parser.error('Follow-up experiments require --data')
    experiments = ['simplex','target','support'] if args.stage == 'all-followups' else [args.stage]
    for experiment in experiments:
        subprocess.run([sys.executable, str(HERE/'teacher_review_experiments.py'),
                        '--experiment', experiment, '--data', str(args.data.resolve())], cwd=str(HERE), check=True)
else:
    if args.data:
        parser.error('Static record verification does not consume --data; select a refit stage.')
    for script in ['analyze_static.py','analyze_buffer.py']:
        subprocess.run([sys.executable, str(HERE/script)], cwd=str(HERE), check=True)
    if not args.skip_plots:
        subprocess.run([sys.executable, str(HERE/'plot_final.py')], cwd=str(HERE), check=True)
print('Requested reproduction stage completed. Original core outputs were not overwritten.')
