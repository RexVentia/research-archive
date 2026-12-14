"""Half-line witness from longitudinal statistics. Run after round 2.
Only the t=138.25 archive is used. All scalar inequalities use fractions.
The tensor readout and imported bounds share the archive arithmetic model.
"""
import os, sys, json, csv, hashlib
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

os.environ['OPENBLAS_NUM_THREADS']='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
SRC=BASE/'第二轮'/'续算'
sys.path.insert(0,str(BASE/'第28格'))
from dress_readout import _Prefix, WORD_ERROR
import numpy as np

D=10**12
def lo(x):
    assert x>=0
    return F(isqrt(int(x*D**2)),D)
def hi(x):
    return lo(x)+F(1,D)
def down(x):
    return f'{int(x*10**8)//10**8}.{int(x*10**8)%10**8:08d}' if x>=0 else str(x)
def shift(x,r):
    assert 0<x<1 and 0<r<F('.1')
    return max(F(),x*(1-2*r*r)-2*r*hi(1-x*x))

def get(p):
    ref=json.loads((SRC/f'high_budget_{p}_138.25.json').read_text(encoding='utf8'))['29']
    file=SRC/f'high_{p}_138.25.npz'
    assert hashlib.sha256(file.read_bytes()).hexdigest()==ref['sha256']
    with np.load(file) as z:
        state=_Prefix(z,22)
    return state,F(ref['ordinary']),F(ref['echo_volume'])

def walsh(m):
    for mask in range(2**m):
        a=F(sum((-1)**((k&mask).bit_count()+(k.bit_count()>m//2)) for k in range(2**m)),2**m)
        if a:yield ''.join('Z' if mask>>j&1 else 'I' for j in range(m)),a

def certify(a,b,d,m):
    A,r,v=a
    B,s,w=b
    assert d<=21 and m<d
    poly=list(walsh(m))
    err=WORD_ERROR*(1+2*sum(abs(c) for _,c in poly))/4
    z=A.expectation(d,'Z')
    u=sum(c*A.expectation(0,q) for q,c in poly)
    t=sum(c*A.expectation(0,q+'I'*(d-m)+'Z') for q,c in poly)
    # Rows are Z_d=+,- and columns are endpoint majority U=+,-.
    P=[(1+i*z+j*u+i*j*t)/4 for i in [1,-1] for j in [1,-1]]
    assert min(P)-err-r-v>=F('.025')
    f=2*(lo((P[1]-err)*(P[2]-err))-hi((P[0]+err)*(P[3]+err)))
    # The determinant contrast is 7-Lipschitz in l1 above cell mass .025.
    h=max(F(0),shift(f,r)-14*v)
    b0=lo(sum(B.expectation(d,k)**2 for k in ['X','Y']))-2*WORD_ERROR
    bmin=max(F(0),shift(b0,s)-2*w)
    margin=h*h+bmin*bmin-1
    assert margin>0
    return dict(d=d,m=m,cell_centers=[str(x) for x in P],cell_error=str(err),
                radii=[str(r),str(s)],trace_errors=[str(v),str(w)],
                majority_Z_center=str(t),det_contrast_center_lower=down(f),
                mixture_lower=down(h*h),B_transverse_sq_lower=down(bmin*bmin),
                W_lower=down(margin),minus_G_lower_nat=down(margin/2))

if __name__=='__main__':
    a,b=get(2),get(1)
    rows=[]
    for d,m in [(20,5),(19,7),(20,7),(21,7)]:
        row=certify(a,b,d,m)
        print(d,m,row['mixture_lower'],row['B_transverse_sq_lower'],row['W_lower'],flush=True)
        rows.append(row)
    (HERE/'certificate.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
