"""Integer check in the product-amplitude gauge; no floating-point identities."""
import numpy as np
from pathlib import Path
import json


def check(n):
    # Gauge basis |x> weighted by the original amplitude. All matrices for
    # 0<p<1 are identical in this basis, because K commutes with total Z.
    dim=1<<n
    A=np.zeros((dim,dim),dtype=np.int64)   # 2 K
    D=np.zeros_like(A)
    B=np.zeros_like(A)                    # gauge of (S+/c + S-/b)/2 at last site
    Q=np.zeros_like(A)                    # 2 Q, ordinary basis
    for row in range(dim):
        A[row,row]=2*(row&1)
        h=1
        for j in range(n):
            z=1-2*((row>>j)&1)
            # (S+/c-S-/b-2Z) in the gauge equals 2[[-1,1],[-1,1]].
            D[row,row]-=h*z
            D[row,row^(1<<j)]+=h*z
            if z==1:
                Q[row,row^(1<<j)]+=h
            h+=2*z
            if j+1<n and ((row>>j)^(row>>(j+1)))&1:
                A[row,row]+=1
                A[row,row^(3<<j)]-=1
        B[row,row^(1<<(n-1))]=1
    err=np.abs(D@A-A@D-2*B).max()
    assert err==0
    H=np.array([n-2*i.bit_count() for i in range(dim)])
    right=np.array([(i>>(n-1))&1 for i in range(dim)])
    # K + mu n_last, with mu=-1/(2H+3) fixed separately for each input sector.
    tuned=(Q@A-A@Q)*(2*H+3)[None,:]-2*Q*(right[None,:]-right[:,None])
    assert not tuned.any()
    flat=np.ones(dim,dtype=np.int64)
    assert np.all(D@flat==0)
    psi=flat
    for power in range(1,n+1):
        new=A@psi
        assert np.all(D@new==2*power*psi)
        psi=new
    return dict(n=n,dimension=dim,matrix_error=int(err),tuned_error=int(abs(tuned).max()),powers_checked=n)


if __name__=='__main__':
    rows=[check(n) for n in range(1,9)]
    result=json.dumps(rows,indent=2)
    (Path(__file__).parent/'ward.json').write_text(result+'\n',encoding='utf8')
    print(result)
