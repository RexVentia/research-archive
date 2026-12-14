"""Recompute the bounds and assert the full overlap of time certificates."""
import csv
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
root=Path(__file__).resolve().parent
work=root/'continuation'
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',XXX_BASE=str(root/'large'),XXX_STUDY=str(root/'original/research/latest_evidence/study'))
def run(script):
    result=subprocess.run([sys.executable,str(work/script)],cwd=root,check=True,env=env,capture_output=True,text=True)
    print(script,result.stdout.strip().splitlines()[-1],flush=True)
def check_time_cells(path,first,last):
    with path.open() as f:rows=list(csv.DictReader(f))
    position=Fraction(first)
    for row in rows:
        assert Fraction(row['left'])==position and Fraction(row['G_lower'])>0
        position=Fraction(row['right'])
    assert position==Fraction(last)
    return len(rows)
for script in ('sector_check.py','sector_bounds.py','prefix.py','shell_evidence.py','verify/shell_window.py','ward/fixed_dicke.py','ward/shared_dicke.py','covariance/verify_scalar.py'):run(script)
assert check_time_cells(root/'new/early28.csv',0,52)==689
assert check_time_cells(root/'new/mid28.csv',52,'589/6')==1108
assert Fraction('589/6')>=98
assert check_time_cells(work/'prefix_extended.csv',98,'5191491/50000')==63
with (work/'shell_signed.csv').open() as f:
    row=next(r for r in csv.DictReader(f) if r['method']=='combined')
    assert Fraction(row['G_mean_upper']) < Fraction('-0.0071179')
with (work/'single_trajectory_signs.csv').open() as f: rows=list(csv.DictReader(f))
assert len(rows)==27 and all(Fraction(r['single_trajectory_upper'])<0 for r in rows)
wf=work/'inputs/witnesses_1_to_27.csv'
for w in csv.DictReader(wf.open()):
    prior=root/'original/research'/w['source_relative_to_research']
    with prior.open() as stream: original=list(csv.DictReader(stream))[int(w['source_csv_line'])-2]
    assert Fraction(original[w['source_column']])<=Fraction(w['gap_upper_nat'])
print('Verified the 27 signed implications, continuous positive prefix, and full shell mean.')
