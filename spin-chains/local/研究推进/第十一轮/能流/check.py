"""Bulk continuity, linear spin modes and two archived A states."""
from pathlib import Path
from math import sqrt, log
import json
import numpy as np

here = Path(__file__).resolve().parent
def twoh(n,i,j=None):
    if j is None:
        j=(i+1)%n
    a,b=1<<(n-1-i),1<<(n-1-j)
    ids=np.arange(1<<n)
    p=ids ^ np.where((ids//a ^ ids//b)&1,a+b,0)
    eye=np.eye(len(ids),dtype=np.int64)
    return eye-eye[p]
def com(a,b):
    return a@b-b@a
def exact():
    # a = 2 h, c = -4i J, w = 8 Pflux
    a=[twoh(6,i) for i in range(5)]
    h=sum(a)
    c=lambda j:com(a[j-1],a[j])
    w=lambda j:2*a[j]-com(c(j),a[j+1])
    for j in (2,3):
        assert not np.any(com(h,a[j])-c(j)+c(j+1))
        assert not np.any(com(h,c(j))+w(j-1)-w(j))
        A,B,C=a[j-1:j+2]
        U=B@(A-C)
        AC=A@C
        assert not np.any(2*w(j)-2*(2*B-A-C)-U.T@U-2*(AC@B+B@AC))
    a=[twoh(4,i) for i in range(4)]
    v=np.zeros(16,dtype=int)
    v[[3,6,9,12]]=[1,-1,-1,1]
    assert np.array_equal(sum(a)@v,2*v)
    assert np.array_equal(sum(w(j) if j<3 else 2*a[3]-com(c(3),a[0]) for j in range(4))@v,-8*v)
    return dict(periodic_H=1,periodic_flux=-1)
def mats(n):
    states=np.arange(2**n)
    bits=((states[:,None]>>np.arange(n-1,-1,-1))&1)
    D=bits@(n-1-2*np.arange(n))
    count=bits.sum(1)
    Q=np.stack([np.where(count==k,D,0) for k in range(1,n)],axis=1).astype(float)
    Q/=np.linalg.norm(Q,axis=0)
    g=6/(n*(n*n-1))*(Q@Q.T)
    sym=np.stack([count==k for k in range(n+1)],axis=1).astype(float)
    sym/=np.linalg.norm(sym,axis=0)
    return g,sym
def modes():
    checked=[]
    for n in range(2,8):
        g,S=mats(n)
        u=6/(n*(n*n-1))
        avg=sum(u*(i+1)*(n-i-1)*twoh(n,i)/2 for i in range(n-1))
        # Insert the same oriented singlet into a symmetric (n-2)-site state.
        N=1<<(n-2)
        ids=np.arange(N)
        count=np.array([int(k).bit_count() for k in ids])
        sym=np.stack([count==k for k in range(n-1)],axis=1).astype(float)
        sym/=np.linalg.norm(sym,axis=0)
        V=np.zeros((1<<n,n-1))
        for i in range(n-1):
            shift=1<<(n-2-i)
            base=(ids//shift)*(4*shift)+(ids%shift)
            part=u*(i+1)*(n-i-1)*sym/sqrt(2)
            V[base+shift]+=part
            V[base+2*shift]-=part
        assert np.linalg.norm(V@V.T-g)<1.e-12
        assert np.linalg.eigvalsh(avg-g)[0]>-1.e-12
        assert np.linalg.norm(avg@g-u*g)<1.e-12
        if n==3:assert np.linalg.norm(g-twoh(3,0,2)/8)<1.e-12
        # Z instead of X by rotational covariance
        Z=lambda i:1-2*((np.arange(1<<n)>>(n-1-i))&1)
        f=lambda i,j:(Z(i)-Z(j))[:,None]*(np.eye(1<<n)-twoh(n,i,j))
        W=n*n*(n*n-1)/12
        A=sum((j-i)*f(i,j) for i in range(n) for j in range(i+1,n))/W
        y=A@S
        assert np.linalg.norm(g@y-u*y)<1.e-12
        assert np.linalg.norm(y.T@y-2*u*S.T@((1-Z(0)*Z(1))[:,None]*S))<1.e-12
        checked.append(n)
    return checked
def archived(rank,steps):
    name=f'N151_D{rank}_s{steps}_p2_t180.npz'
    with np.load(here.parents[1]/'第三轮'/'长链'/name) as z:
        a=[z[f'arr_{i}'] for i in range(len(z.files))]
    left=[np.ones((1,1))]
    for A in a:
        left.append(sum(t.conj().T@left[-1]@t for t in A.transpose(1,0,2)))
    right=[np.ones((1,1))]
    for A in reversed(a):
        right.append(sum(t@right[-1]@t.conj().T for t in A.transpose(1,0,2)))
    right.reverse()
    norm=left[-1][0,0].real
    assert norm>0 and abs(right[0][0,0]-norm)<1.e-10
    def rho(j,n):
        x=a[j]
        for A in a[j+1:j+n]:
            x=np.tensordot(x,A,axes=(-1,0))
        x=x.reshape(x.shape[0],2**n,x.shape[-1])
        B=left[j]@x.transpose(1,0,2)@right[j+n]
        y=B.reshape(2**n,-1)@x.transpose(1,0,2).reshape(2**n,-1).conj().T/norm
        assert abs(np.trace(y)-1)<1.e-10
        return y.real
    R=sqrt(180)
    js=[j for j in range(len(a)) if 1.85<=(j+.5)/R<=2.05]
    rows=[]
    for n in range(2,7):
        g,_=mats(n)
        u=6/(n*(n*n-1))
        avg=sum(u*(i+1)*(n-i-1)*twoh(n,i)/2 for i in range(n-1))
        # Same left endpoints as the theorem. Average energy includes bonds outside the band.
        y=sum(rho(j,n) for j in js)
        eg,ea=np.trace(g@y),np.trace(avg@y)
        assert -1.e-11<=eg<=ea+1.e-11
        rows.append(dict(L=n,g=round(eg,10),weighted=round(ea,10),scaled=round(R*eg/log(R),9)))
    return dict(name=name,js=js,raw_norm_sq=round(norm,11),rows=rows)
if __name__=='__main__':
    results=dict(exact=exact(),mode_checks=modes(),t180=[archived(32,4),archived(48,8)])
    text=json.dumps(results,ensure_ascii=False,indent=2)
    (here/'checks.json').write_text(text+'\n',encoding='utf-8')
    print(text)
