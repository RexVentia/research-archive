"""A single-copy resolvent certificate. The sparse solver only proposes integers."""
from pathlib import Path
from fractions import Fraction as F
import json
import sys
import numpy as np
from scipy.sparse import csc_matrix,eye
from scipy.sparse.linalg import splu

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'半线'))
from check_weighted import build,masks,sqrt_up,read_gap,report

GRID=10**11


def squared(x,y,w):
    return sum(int(v)*(int(a)**2+int(b)**2) for a,b,v in zip(x,y,w))


def solve(states,p,time,k,site):
    # In these coordinates the integer matrix is 4(K-p).
    edges,w=build(states,p)
    n=len(states)
    edges.extend((i,i,-p) for i in range(n))
    row,col,data=zip(*edges)
    H=csc_matrix((np.array(data,dtype=np.int64),(row,col)),shape=(len(w),n))
    h=time/(4*k)
    a,b=h.numerator,h.denominator
    lu=splu((eye(n)+1j*float(h)*H[:n]).tocsc())
    x=np.zeros(n,dtype=np.int64)
    y=x.copy()
    x[0]=GRID
    second=H@(H[:n]@x)
    moment=sqrt_up(F(squared(second,np.zeros_like(second),w),256*GRID**2))
    blur=time**2*moment/(2*k)
    # Check the sparse multiplies and additions cannot overflow signed int64.
    row_norm=int(abs(H).sum(axis=1).max())
    assert 2*GRID*(a*row_norm+2*b)<2**62 and GRID*row_norm**2<2**62
    inside=outside=F(0)
    for _ in range(k):
        z=lu.solve(x+1j*y)
        assert np.max(np.abs(z))<1.99*GRID
        u=np.rint(z.real).astype(np.int64)
        v=np.rint(z.imag).astype(np.int64)
        re=-a*(H@v)
        im=a*(H@u)
        re[:n]+=b*(u-x)
        im[:n]+=b*(v-y)
        inside+=sqrt_up(F(squared(re[:n],im[:n],w[:n]),(b*GRID)**2))
        outside+=sqrt_up(F(squared(re[n:],im[n:],w[n:]),(b*GRID)**2))
        x,y=u,v
    radius=blur+inside+outside
    lo,hi=read_gap(states,p,x.tolist(),y.tolist(),w[:n],radius,site,GRID)
    return lo,hi,dict(blur=report(blur)[1],inside=report(inside)[1],outside=report(outside)[1],
                      delta=[report(lo)[0],report(hi)[1]])


def check(radius,k,time,site):
    states=masks(radius)
    al,ah,a=solve(states,2,time,k,site)
    bl,bh,b=solve(states,1,time,k,site)
    return dict(d=site,t=str(time),k=k,L=radius,dimension=len(states),A=a,B=b,
                gap=[report(al-bh)[0],report(ah-bl)[1]])


if __name__=='__main__':
    data=[check(8,k,F(5,2),1) for k in (512,2048)]
    out=json.dumps(data,indent=2)
    print(out)
    (HERE/'static_result.json').write_text(out+'\n',encoding='utf8')
