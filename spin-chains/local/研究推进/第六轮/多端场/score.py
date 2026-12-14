"""Finite samples of the leading projection bound. No dynamics certification."""
from pathlib import Path
import csv,math
import numpy as np
from fractions import Fraction as F
from gram import K
D=Path(__file__).resolve().parent
R=D.parents[1]/'第五轮'
def read(path,cols='X Y Z'):
    with path.open() as f:
        return {(int(float(r['t'])),int(r['d'])):np.array([float(r[c]) for c in cols.split()]) for r in csv.DictReader(f)}
def orig(p):
    return {k:np.array([2*x,-2*y,1-2*z]) for k,(x,y,z) in read(R/f'远区关联/N431_D16_s2_p{p}.csv','cre cim y').items()}
A,B=orig(2),orig(1)
P=read(R/'分支演化/N431_D16_s2_p2.csv','X0 Y0 Z0')
W=[read(D/f'N351_D16_s2_k{k}.csv') for k in (3,5,7,9,11)]
for i,g in enumerate(W):
    assert len(g)==61*60 and all((t,d) in g for t in range(0,301,5) for d in range(60))
    if i<2:
        prev=read(R/f'端场/field_{3+2*i}.csv')
        print('same step/rank, different N: max vector difference for t<=200, d<=30',max(np.linalg.norm(g[k]-v) for k,v in prev.items() if k[0]<=200 and k[1]<=30))
def h(z):
    return sum(-x*math.log(x) for x in ((1+z)/2,(1-z)/2) if x>0)
def C(r):return h(r[2])-h(np.linalg.norm(r))
def gamma(n,branch):
    G=np.array([[float(K(i,j,F(1,2)))-1 for j in range(1,n+1)] for i in range(1,n+1)]).reshape(n,n)
    if branch:
        G=np.pad(G,((0,1),(0,1)),constant_values=-1);G[-1,-1]=3
    return G
with (D/'scores.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow('band t d0 d1 n P cond M_A minusG Tproxy_z Mproj_z Mproj_all Jz Jall'.split())
    for band,lo,hi in [('middle',1.45,1.70),('inner',1.2,1.60),('outer',1.6,1.85)]:
        for t in range(50,301,5):
            keys=[(t,d) for d in range(60) if lo<=(d+.5)/math.sqrt(t)<=hi]
            def avg(g):return np.mean([g[k] for k in keys],axis=0)
            a,b=avg(A),avg(B)
            true=np.mean([C(B[k])-C(A[k]) for k in keys])
            M=np.mean([1-A[k]@A[k] for k in keys])
            for n in range(6):
                for branch in (0,1):
                    if not n+branch:continue
                    G=gamma(n,branch)
                    X=np.array([avg(g)-a for g in W[:n]+[P]*branch])
                    Y=np.linalg.solve(np.linalg.cholesky(G),X)
                    z=Y[:,2]@Y[:,2];all3=np.sum(Y*Y)
                    def J(v):return C(b)-h(a[2])+h(math.sqrt(max(0,1-v)))
                    w.writerow([band,t,keys[0][1],keys[-1][1],n,branch,np.linalg.cond(G),M,true,a[2]**2+z,z,all3,J(z),J(all3)])
                    if band=='middle' and t==300:print(n,branch,*(round(x,6) for x in [np.linalg.cond(G),M,true,z,all3,J(z),J(all3)]))
