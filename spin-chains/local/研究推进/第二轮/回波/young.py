"""Two-row Young orthogonal form of a string of spin-1/2 swaps."""
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
import numpy as np


def paths(n, k):
    if k < 0 or 2*k > n:
        return []
    if n == 0:
        return [()]
    return [p+(row,) for row in (0,1) for p in paths(n-1,k-row)]


def projectors(n,k):
    tabs = paths(n,k)
    index = {p:i for i,p in enumerate(tabs)}
    for j in range(n-1):
        h = np.zeros((len(tabs),len(tabs)))
        for i,p in enumerate(tabs):
            a,b = p[j:j+2]
            gap = (p[:j+1].count(b)-b)-(p[:j].count(a)-a)
            h[i,i] = (1-1/gap)/2
            if abs(gap)>1:
                other = index[p[:j]+(b,a)+p[j+2:]]
                h[i,other] = -np.sqrt(1-1/gap**2)/2
        yield h


def blocks(span):
    for k in range(1,(span+1)//2+1):
        left,*bulk,right = projectors(span+1,k)
        cut = np.flatnonzero(np.diag(left))
        outside = np.flatnonzero(1-np.diag(left))
        yield sum(bulk),right,cut,outside
