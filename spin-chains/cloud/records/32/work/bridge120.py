"""Transfer the directly refined radius onto the older 120 restart, in extended precision."""
from windows import *
import numpy as np

def distance(p,source):
    z=np.clongdouble;assert np.finfo(np.longdouble).eps<=2**-63
    a=np.load(PRIOR/'work24'/f'checkpoint_{p}_120.npz');b=np.load(HERE/'refined'/f'state_{source}_{p}_120.npz')
    assert len(a.files)==len(b.files)==114
    X=np.ones((1,1),dtype=z)
    for j in range(113,-1,-1):
        A=a[f'arr_{j}'].astype(z);B=b[f'arr_{j}'].astype(z)
        assert max(A.shape+B.shape)<=140
        if j:
            for U in (A,B):
                V=U.reshape(U.shape[0],-1)
                assert np.linalg.norm(V)<12
                assert np.linalg.norm(V@V.conj().T-np.eye(V.shape[0]))<2e-12
        else:
            na=np.vdot(A,A).real;nb=np.vdot(B,B).real;assert .99<na<1.01 and .99<nb<1.01
        assert np.linalg.norm(X)<1.02*np.sqrt(min(X.shape))
        X=sum(A[:,s,:]@X@B[:,s,:].conj().T for s in (0,1))
    # Details in proof.md: 114 contractions, both chains' polar corrections,
    # extended-precision dot, normalization and modulus budget below 2e-9.
    diff=F(str(na))+F(str(nb))-2*F(str(abs(X[0,0])))+F(5,10**9)
    return sqrtb(max(F(0),diff))[1]
if __name__=='__main__':
    p=int(sys.argv[1]);source=int(sys.argv[2]) if len(sys.argv)>2 else 100
    d=distance(p,source);e=err(p,'new' if source==100 else 'fast110',F(120),True);old=cf.center_start(120,p)
    row=[p,*[cf.core.outward(x,True,10**12) for x in (d,e,e+d,old)],source]
    header=['pnum','distance','direct_radius','transferred_radius','previous_radius','source_start']
    with (OUT/f'bridge_part_{p}_{source}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(header);w.writerow(row)
    choices=[]
    for path in OUT.glob(f'bridge_part_{p}_*.csv'):
        with path.open() as f:choices.append(next(csv.DictReader(f)))
    selected=min(choices,key=lambda v:F(v['transferred_radius']))
    with (OUT/f'bridge_120_{p}.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=header);w.writeheader();w.writerow(selected)
    print(row,flush=True)
