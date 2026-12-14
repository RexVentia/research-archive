"""Collective first moments, connected dots and exchange energies from saved MPS."""
from pathlib import Path
import csv, importlib.util
import numpy as np

DIR = Path(__file__).resolve().parent
SRC = DIR.parent/"next-shell"
spec=importlib.util.spec_from_file_location("shell_verify",SRC/"verify.py")
ver=importlib.util.module_from_spec(spec)
spec.loader.exec_module(ver)
I = np.eye(2)
S=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,
   np.array([[1,0],[0,-1]])/2]


def measure(p,t,n=20):
    filename = SRC/f"state_{p}_72_144_36_{t}.npz"
    book=np.load(filename)
    a=[book[f"arr_{j}"] for j in range(72)]
    for pos,v in enumerate(a):
        m=v.reshape(v.shape[0],-1)
        assert m.shape[0] <= 36 and m.shape[1] <= 72
        assert np.linalg.norm(m@m.conj().T-np.eye(m.shape[0])) < (1e-7 if pos == 0 else 1e-11)
    def step(env,v,op):
        assert np.linalg.norm(env) < 1.001
        out=0.
        for j in range(2):
            for k in range(2):
                if op[j,k]:
                    out=out+op[j,k]*(v[:,j,:].conj().T@(env@v[:,k,:]))
        return out
    def val(env):
        return float(np.trace(env).real)
    left=[np.ones((1,1))]
    for v in a[:n]:
        left.append(step(left[-1],v,I))
    mass=[val(m) for m in left]
    assert all(abs(z-1)<1e-7 for z in mass)
    spin=np.array([[val(step(left[j],a[j],s))/mass[j+1] for s in S] for j in range(n)])
    dot={}
    for i in range(n):
        acc=[step(left[i],a[i],s) for s in S]
        for j in range(i+1,n):
            dot[i,j]=sum(val(step(m,a[j],s)) for m,s in zip(acc,S))/mass[j+1]
            acc=[step(m,a[j],I) for m in acc]
    return spin,dot


def main():
    pairs=[]; blocks=[]
    for t in (25,32,40,45,50):
        l,r=(ver.shell(t)[0],ver.shell(t)[-1])
        A,dota=measure(2,t);B,dotb=measure(1,t)
        error_A=float(ver.c.radius(ver.load(2)[t],72,144)); error_B=float(ver.c.radius(ver.load(1)[t],72,144))
        for i in range(l,r):
            for j in range(i+1,r+1):
                for p,mu,dot,err in ((2,A,dota,error_A),(1,B,dotb,error_B)):
                    # Difference in <spin dot> <= radius by spectral diameter=1.
                    # |mu_true-mu_mps|<=radius via a unit direction observable.
                    corr=dot[i,j]-mu[i]@mu[j]
                    pairs.append((t,p,i,j,corr,corr-2*err-1e-6,corr+2*err+1e-6))
        for i in range(l,r+1):
            for j in range(i,r+1):
                k=j-i+1
                ma=np.mean(A[i:j+1],axis=0); mb=np.mean(B[i:j+1,:2],axis=0)
                q=mb@mb-ma@ma
                ea=sum(.25-dota[d,d+1] for d in range(i,j))+(k-1)*(error_A+1e-6)
                eb=sum(.25-dotb[d,d+1] for d in range(i,j))+(k-1)*(error_B+1e-6)
                qlo=q-error_A-error_B-1e-6
                C=(k-1)*(2*k-1)/(6*k)
                lower=qlo-2*np.sqrt(C)*(np.sqrt(ea)+np.sqrt(eb))
                blocks.append((t,i,j,q,qlo,ea,eb,lower))
    for fname,header,data in (
        ('block-checks.csv',('theta','left','right','coarse_m','coarse_lower','EA_upper','EB_upper','individual_lower'),blocks),
        ('connected-checks.csv',('theta','p_over_quarter','left','right','connected','connected_lower','connected_upper'),pairs)):
        with (DIR/fname).open('w') as f:
            writer=csv.writer(f);writer.writerow(header);writer.writerows(data)
    print("Using nearest-neighbor energy, passing nonsingle blocks:",[z for z in blocks if z[2]>z[1] and z[-1]>0])
    print("Largest distance with at least one preparation positive:",
          max(j-i for t,p,i,j,c,cl,ch in pairs if cl>0))


if __name__ == '__main__':
    main()
