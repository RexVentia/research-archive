"""Explore nearby quantum conditional entropy."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,csv
import numpy as np
from scipy.special import entr
D=Path(__file__).resolve().parent
R=D.parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(R/'第四轮/混合度'))
import screen as s
P=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])],complex)

def block(x,a,d,n):
    # rho on n adjacent spins starting d. a[d] contracts left boundary.
    v=x[d].copy()
    for y in x[d+1:d+n]:
        v=np.tensordot(v,y,axes=(-1,0)).reshape(v.shape[0],-1,y.shape[-1])
    return np.einsum('iar,ij,jbr->ba',v.conj(),a[d],v,optimize=True)
def env(x):
    a=[np.eye(1)]
    for v in x:a.append(s.ident(a[-1],v))
    return a
def h(x):return entr((1+x)/2)+entr((1-x)/2)
def H(r):return entr(np.maximum(np.linalg.eigvalsh(r),0)).sum()
def score(r):
    k=len(r)//2
    X,Y=r[:k,:k],r[k:,k:]
    return H(X)+H(Y)-H(X+Y)
def go():
    rows=[]
    for tag,t,paths in [('high',138.25,[s.S/f'high_{p}_138.25.npz' for p in (2,1)]),
                        *[(f'fresh{n}',180,[s.L/f'N151_D{n}_s{h}_p{p}_t180.npz' for p in (2,1)]) for n,h in ((32,4),(48,8))],
                        *[('extended',t,[s.L/f'extend_{p}_t{t}.npz' for p in (2,1)]) for t in (120,140,160,170,180)]]:
        x,y=map(s.read,paths)
        a=env(x);b=s.transverse(y)
        for d in range(10,29):
            r=block(x,a,d,2)
            T=np.array([[np.trace(r@np.kron(i,j)).real for j in P] for i in P])
            assert abs(T[0,0]-1)<1e-9
            F2=np.sum(T[1:,1:]**2)
            Rho=(r+np.kron(P[2],P[2])@r.conj()@np.kron(P[2],P[2]))/2
            p=np.maximum(np.linalg.eigvalsh(Rho)[::-1],0)
            assert abs(4*p@p-1-F2)<1e-10
            single=1-4*(np.sqrt(p[0]*p[1])+np.sqrt(p[2]*p[3]))**2
            pair=1-4*(p[0]*p[1]+p[2]*p[3])
            true=1-(T[1:,0]@T[1:,0]+T[0,1:]@T[0,1:])/2
            assert true+1e-9>=pair>=abs(1-F2)/2-1e-9
            assert 1-T[1:,0]@T[1:,0]>=single-1e-9
            cb=np.log(2)-h(np.linalg.norm(b[d]))
            Y=np.mean([q@q for q in b[d:d+2]])
            rows.append(dict(run=tag,t=t,d=d,x=(d+1)/np.sqrt(t),T_sq=F2,B_pair=Y,
                   M_single_floor=single,M_pair_floor=pair,M_pair=true,
                   W_linear=(1-F2)/2+Y-1,W_spectral=pair+Y-1,W_true=true+Y-1,
                   **{f'conditional_{n}':cb-score(block(x,a,d,n)) for n in (2,3,4)}))
        group=[v for v in rows if v['run']==tag and v['t']==t and 1.2<=v['x']<=1.6]
        print(tag,t,[(k,round(np.mean([v[k] for v in group]),5)) for k in ('W_linear','W_spectral','W_true','conditional_4')],flush=True)
    with (D/'explore.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':go()
