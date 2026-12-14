"""Exact checks on the one-magnon dispersion curve and a uniform-product preparation."""
from charge import matrices
import numpy as np

def remainder(n,s):
    h,q,_=matrices(n,s)
    return q-(2*h@h@h-6*h@h-2*h)  # eight times R

for n in range(2,22):
    assert not np.any(remainder(n,1))
    assert not np.any(remainder(n,0))
for s in range(4):
    words=[a for a in range(8) if a.bit_count()==s]
    projector=np.array([24*int((a&3)==3) for a in words])
    assert np.array_equal(remainder(3,s).sum(axis=1),projector)
print('vacuum and one-magnon rows, and all four three-site product sectors: verified')
