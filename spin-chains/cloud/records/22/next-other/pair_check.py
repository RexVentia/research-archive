"""Read the shell MPS checkpoints and enclose the physical connected spin correlation."""
from pathlib import Path
import csv,sys,itertools
from fractions import Fraction as F
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'next-shell'))
import verify
ops=("i","x","y","z")
pairs={"i":((0,0,1),(1,1,1)),"x":((0,1,1),(1,0,1)),"y":((0,1,-1j),(1,0,1j)),"z":((0,0,1),(1,1,-1))}
def transfer(a,E,op):
    return sum(c*((a[:,s,:].conj() @ E) @ a[:,t,:].T) for s,t,c in pairs[op])
def observe(a,selected):
    E=np.ones((1,1))
    for j in reversed(range(len(a))):
        E=transfer(a[j],E,selected.get(j,"i"))
        assert np.linalg.norm(E,"fro")<=6.001
    assert abs(E[0,0].imag)<1e-9
    return E[0,0].real
def list_pairs(t,p):
    z=np.load(ROOT/'next-shell'/f'state_{p}_72_144_36_{t}.npz')
    a=[z[f'arr_{j}'] for j in range(72)]
    for x in a[1:]:
        W=x.reshape(x.shape[0],-1)
        assert np.linalg.norm(W@W.conj().T-np.eye(len(W)),"fro")<1e-10
    norm=observe(a,{})
    assert abs(norm-1)<1e-7
    I=verify.shell(F(t))
    assert max(I)<22
    E=verify.c.radius(verify.load(p)[F(t)],72,144)
    r={i:np.array([observe(a,{i:o})/norm for o in ops[1:]]) for i in I}
    ds={}
    for i,j in itertools.combinations(I,2):
        dot=sum(observe(a,{i:o,j:o})/norm for o in ops[1:])
        C=dot-r[i]@r[j]
        rad=8*float(E)+2e-5
        ds[(i,j)]=(C-rad,C+rad)
    return ds
def main():
    with (Path(__file__).parent/'correlations.csv').open('w') as f:
        w=csv.writer(f); w.writerow(('theta','d1','d2','CA_lo','CA_hi','CB_lo','CB_hi','CAminusCB_lo'))
        for t in (25,32,40,45,50):
            if not all((ROOT/'next-shell'/f'state_{p}_72_144_36_{t}.npz').exists() for p in (1,2)):continue
            a=list_pairs(t,2); b=list_pairs(t,1)
            for (i,j),(l,h) in a.items():
                ll,hh=b[i,j]
                w.writerow([t,i,j,np.floor(l*1e5)/1e5,np.ceil(h*1e5)/1e5,np.floor(ll*1e5)/1e5,np.ceil(hh*1e5)/1e5,np.floor((l-hh)*1e5)/1e5])
            print(t,'min A',min(i[0] for i in a.values()),'min B',min(i[0] for i in b.values()),'range diff lower',min(a[k][0]-b[k][1] for k in a),max(a[k][0]-b[k][1] for k in a))
if __name__=='__main__': main()
