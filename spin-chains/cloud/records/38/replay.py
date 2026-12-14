"""Replay all current certificates in a clean process per calculation."""
from pathlib import Path
from fractions import Fraction as F
import csv, json, os, subprocess, sys
root=Path(__file__).resolve().parent
work=root/'new'
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',XXX_BASE=str(root/'large'),XXX_STUDY=str(root/'original/research/latest_evidence/study'))
for name in ('early_proof','mid28','shells','independent120','cert28','joint_shell'):
    proc=subprocess.run([sys.executable,str(work/f'{name}.py')],cwd=root,env=env,check=True,stdout=subprocess.PIPE,text=True)
    print(name,proc.stdout.strip().splitlines()[-1],flush=True)
    if name=='joint_shell':assert 'TOTAL' in proc.stdout
ends=[('early28.csv',F(0),F(52),689),('mid28.csv',F(52),F(589,6),1108)]
for file,t,end,count in ends:
    with (work/file).open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==count
    for row in rows:
        assert F(row['left'])==t and F(row['G_lower'])>0
        t=F(row['right'])
    assert t==end
s=json.loads((work/'cap28.json').read_text())
assert next(F(r[2]) for r in s['intervals'] if F(r[0])==F(3,4))<F('-0.0007781')
assert any(F(w[0])==F('0.77') and F(w[6])>F('0.00028211') for w in s['witnesses'])
with (work/'shells.csv').open() as f:
    row=next(r for r in csv.DictReader(f) if r['R']=='17')
    assert F(row['mean_upper'])<F('-.03085')
print('All closed time cells and reported signs checked.')
