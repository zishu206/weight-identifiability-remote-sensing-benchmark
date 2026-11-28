# -*- coding: utf-8 -*-
"""Recompute final summaries and figures from saved records; optionally refit buffers."""
from pathlib import Path
import argparse, subprocess, sys
HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--refit',action='store_true',help='Run 450 new buffer fits before summarizing; requires --data.')
parser.add_argument('--data',type=Path,help='Path to the separately supplied common_domain.npz.')
parser.add_argument('--skip-plots',action='store_true')
args=parser.parse_args()
if args.refit:
    if args.data is None:
        parser.error('--refit requires --data')
    cmd=[sys.executable,str(HERE/'run_buffer.py'),'--data',str(args.data.resolve())]
    subprocess.run(cmd,check=True)
for script in ['analyze_static.py','analyze_buffer.py']:
    subprocess.run([sys.executable,str(HERE/script)],check=True)
if not args.skip_plots:
    subprocess.run([sys.executable,str(HERE/'plot_final.py')],check=True)
print('Final reproduction completed. Original core outputs were not overwritten.')
