"""Rebuild the progress report's tables from the bundled numerical checkpoint readouts."""
from pathlib import Path
import os
import subprocess
import sys
path=Path(__file__).resolve().parent
env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
jobs=[
    ('coupon.py',[]),('check_algebra.py',[]),
    ('check_coeff.py',[]),
    ('retime.py',['--pieces','384','--output',str(path/'retimed_nodes.csv')]),
    ('continuous27.py',[]),('first27.py',[]),('window_retest.py',['verify']),
    ('order_cert.py',['--sharpen','--sites','18,19,20,21,22,23,24,25,26,27,28','--begin','133','--end','135','--half','1/48','--pieces','32','--output',str(path/'order_window_sharp.csv')]),
    ('averaged_witness.py',[]),('audit_summary.py',[])]
for script,args in jobs:
    print(script,flush=True)
    subprocess.run([sys.executable,str(path/script),*args],env=env,check=True)
