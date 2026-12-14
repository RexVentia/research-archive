"""Independent small-chain numerical check of the rational Gram finite-chain component."""
import sys,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from gram import N,coefficients
def base():
    ix=np.arange(1<<N);rows=list(ix);cols=list(ix);val=list(ix&1)
    for j in range(N-1):
        s=ix[((ix>>j)^(ix>>(j+1)))&1!=0];r=s^(3<<j)
        rows.extend(s);cols.extend(r);val.extend([-.5]*len(s))
        rows.extend(s);cols.extend(s);val.extend([.5]*len(s))
    return coo_matrix((val,(rows,cols)),shape=(len(ix),)*2).tocsr()
H=base()
for p in (1,2):
    v=np.array([(p/4)**(i.bit_count()/2)*(1-p/4)**((N-i.bit_count())/2) for i in range(1<<N)])
    a=coefficients(p)
    for t in [F(1,16),F(7,4),F(7,2)]:
        w=expm_multiply((-1j*float(t))*H,v)
        chi=sum(complex(1 if j%2==0 else 0,-1 if j%2 else 0)*float(z*t**j) for j,z in enumerate(a))
        # Re-sum the power series exactly for the finite chi before round-to-nearest.
        r=float(sum(a[j]*t**j for j in range(0,len(a),2)));s=float(sum(a[j]*t**j for j in range(1,len(a),2)))
        err=abs(abs(np.vdot(v,w))**2-(r*r+s*s));assert err<1e-10
        print('pnum',p,'t',t,'absolute_error',format(err,'.4g'))
