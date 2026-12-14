from pathlib import Path
import sys,csv
from fractions import Fraction as F
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'new25-run'))
from confirm import branch,calculate
settings=[('old',100,F('119.5')),(100,100,F('116.2')),(100,100,F('119.5')),(100,100,F('120')),(120,120,F('125.9')),(120,120,F('129.5')),(120,120,F('132'))]
with Path(__file__).with_name('named_candidates.csv').open('w') as f:
    w=csv.writer(f);w.writerow('theta,d,epsilon,Glo,Ghi,Ar,Br,Av,Bv,Af,Bf,branchA,branchB'.split(','))
    for A,B,t in settings:
        a,b=branch(A,2),branch(B,1)
        if t in a[0] and t in b[0]:
            row=calculate(a,b,t,25,F(0),850)
            w.writerow([*row,A,B]);f.flush()
            print(A,B,*row[:5],flush=True)
