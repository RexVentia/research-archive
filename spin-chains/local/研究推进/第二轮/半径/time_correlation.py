"""Exploratory two-time entropy gradient correlations. No sign certificate."""

import csv
import os
from pathlib import Path

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
import numpy as np
from scipy.linalg import svd

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1]/"第28格"
D = 29
RANK = 26
STEPS = 8
I = np.eye(2)
Z = np.diag([1, -1])
X = np.array([[0,1],[1,0]])
PAULI = np.array([X,1j*X@Z,Z])


def inner(a,b):
    env = np.ones((1,1))
    for x,y in zip(a,b):
        env = sum(x[:,s,:].conj().T @ env @ y[:,s,:] for s in range(2))
    return env.item()


def apply(a,op):
    result = a.copy()
    result[D] = np.einsum("st,ltj->lsj",op,a[D])
    return result


def tangent(a):
    norm = inner(a,a).real
    v = np.array([inner(a,apply(a,m)).real/norm for m in PAULI])
    r = np.linalg.norm(v)
    z = v[2]
    g = v*np.arctanh(r)/r
    g[2] -= np.arctanh(z)
    op = np.einsum("a,ast->st",g,PAULI) - np.dot(g,v)*I
    scale = np.sqrt(g@g-(g@v)**2)
    return apply(a,op/(np.sqrt(norm)*scale)),scale


def canonical(a):
    for j in range(len(a)-1,0,-1):
        l,_,r = a[j].shape
        q,t = np.linalg.qr(a[j].reshape(l,-1).conj().T)
        a[j] = q.conj().T.reshape(-1,2,r)
        a[j-1] = a[j-1] @ t.conj().T


def evolve(a):
    phase = np.exp(-0.5j/STEPS)
    edge = np.diag([1.,phase])
    a[0] = np.einsum("st,ltj->lsj",edge,a[0])
    for right in (True,False):
        for j in (range(len(a)-1) if right else range(len(a)-2,-1,-1)):
            x,y = a[j:j+2]
            l,_,m = x.shape
            r = y.shape[2]
            t = (x.reshape(2*l,m) @ y.reshape(m,2*r)).reshape(l,2,2,r)
            t = ((1+phase)*t+(1-phase)*t.swapaxes(1,2))/2
            u,s,v = svd(t.reshape(2*l,2*r),full_matrices=False,check_finite=False)
            k = min(RANK,len(s))
            u,v = u[:,:k],v[:k]
            if right:
                v = s[:k,None]*v
            else:
                u = u*s[:k]
            a[j:j+2] = u.reshape(l,2,k),v.reshape(k,2,r)
    a[0] = np.einsum("st,ltj->lsj",edge,a[0])


def run(p,writer):
    with np.load(OLD/"高键维检查点"/f"state_{p}_135.npz") as z:
        a = [z[f"site_{j}"] for j in range(114)]
    b,s0 = tangent(a)
    canonical(b)
    for i in range(1,9*STEPS+1):
        evolve(a)
        evolve(b)
        if i%(STEPS//2):
            continue
        v,s = tangent(a)
        corr = inner(b,v).real/np.sqrt(inner(b,b).real)
        ratio = np.sqrt(s*s+s0*s0+2*s*s0*corr)/(s+s0)
        writer.writerow([p,135+i/STEPS,s0,s,corr,ratio,inner(b,b).real])


if __name__ == "__main__":
    with (HERE/"time_correlation.csv").open("w",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["p","t","sigma135","sigma","correlation","equal_weight_ratio","perturbed_norm2"])
        for p in (2,1):
            run(p,writer)
            f.flush()
