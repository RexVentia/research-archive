"""Check the tuned right boundary, the polar embedding, and the two energy filters."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import math,json
import numpy as np
from scipy.linalg import svd,eigh
from scipy.integrate import quad

HERE=Path(__file__).resolve().parent
a,b=2.3,2.7
C=a*b/(b-a)

def sector(n,k):
    return [i for i in range(1<<n) if i.bit_count()==k]

def twice_q(n,k):
    x,y=sector(n,k),sector(n,k-1)
    ids={w:i for i,w in enumerate(y)}
    Q=np.zeros((len(y),len(x)),dtype=np.int64)
    for i,w in enumerate(x):
        h=1
        for d in range(n):
            if w>>d&1:
                Q[ids[w^(1<<d)],i]=h
                h-=2
            else:h+=2
    return Q

def integer_K(n,k,den,last=None):
    # Scale by 2*den. last=j gives prefix L_j with no right field.
    basis=sector(n,k)
    ids={w:i for i,w in enumerate(basis)}
    K=np.zeros((len(basis),)*2,dtype=np.int64)
    for i,w in enumerate(basis):
        K[i,i]=2*den*(w&1)
        if last is None:K[i,i]-=2*(w>>(n-1))
        for j in range(n-1 if last is None else last):
            if (w^(w>>1))>>j&1:
                K[i,i]+=den
                K[ids[w^(3<<j)],i]-=den
    return K

def local(n,k,d):
    x,y=sector(n,k),sector(n,k-1)
    ids={w:i for i,w in enumerate(y)}
    S=np.zeros((len(y),len(x)),dtype=np.int64)
    for i,w in enumerate(x):
        if w>>d&1:S[ids[w^(1<<d)],i]=1
    return S,np.diag([1-2*(w>>d&1) for w in x])

def check_algebra():
    pairs=0
    mind=1.
    for n in range(2,11):
        for k in range(1,(n+1)//2+1):
            den=2*(n-2*k)+3
            q=twice_q(n,k)
            assert np.array_equal(q@integer_K(n,k,den),integer_K(n,k-1,den)@q)
            s=svd(q,compute_uv=False)
            mind=min(mind,s[-1]/s[0])
            assert s[-1]>1e-10
            for d in range(n-1):
                # [2Q,2L]=2 S+
                assert np.array_equal(q@integer_K(n,k,1,d)-integer_K(n,k-1,1,d)@q,2*local(n,k,d)[0])
            pairs+=1
    return pairs,float(mind)

def kernel(x):
    y=np.minimum(np.abs(x),1.)
    return np.where(y<1,(1-y)*np.cos(np.pi*y)+np.sin(np.pi*y)/np.pi,0.)

def check_kernel():
    # Direct autocorrelation of the compactly supported L2-normalized cosine.
    err=0
    for z in np.linspace(0,1,81):
        g=quad(lambda t:2*math.cos(math.pi*t)*math.cos(math.pi*(t+z)),-.5,.5-z)[0]
        err=max(err,abs(g-kernel(z)))
    return float(err)

def dicke(n):
    return np.ones(n)/math.sqrt(n)

def terms(E,V,G,U,S,x,y,Emax):
    # <x|e^iHt S e^-iKt|y>
    c=(V.T@x)[:,None]*(V.T@S@U)*(U.T@y)[None,:]
    w=E[:,None]-G[None,:]
    keep=(E[:,None]<=Emax)&(G[None,:]<=Emax)
    return w[keep],c[keep]

def power(w,c,R,width,pair):
    if width:
        idx=np.abs(w)<width
        w,c=w[idx],c[idx]*kernel(w[idx]/width)
    result=0.
    for start in range(0,len(c),64):
        v=w[start:start+64,None]-w[None,:]
        # Independent integration formula for normalized real part of the Laplace difference.
        k=C*(a/(a*a+(R*R*v)**2)-b/(b*b+(R*R*v)**2))
        if pair:k*=kernel(v/pair)
        result+=c[start:start+64]@(k@c)
    return result

def test(n,R,k):
    den=2*(n-2*k)+3
    H=integer_K(n,k,den)/(2*den)
    J=integer_K(n,k-1,den)/(2*den)
    q=twice_q(n,k)
    u,s,v=svd(q,full_matrices=False)
    V=v.T@u.T
    assert np.linalg.norm(V.T@V-np.eye(len(J)))<1.e-11
    assert np.linalg.norm(H@V-V@J)<1.e-10
    e,X=eigh(H)
    f,Y=eigh(J)
    x=dicke(len(e));y=dicke(len(f))
    checks=[]
    for Emax,width,pair in [(np.inf,None,None),(1.6,.8,None),(1.6,.8,.42)]:
        out=[]
        for d in range(R,2*R):
            S,Z=local(n,k,d)
            cross=terms(f,Y,e,X,S,y,x,Emax)
            same=terms(e,X,e,X,V@S,V@y,x,Emax)
            z=terms(e,X,e,X,Z,x,x,Emax)
            def calc(t):return power(*t,R,width,pair)
            c1,c2=calc(cross),calc(same)
            assert abs(c1-c2)<1.e-10
            if width is None:
                for t in (0.,.25,1.7,6.):
                    phi=X@(np.exp(-1j*t*e)*(X.T@x))
                    chi=Y@(np.exp(-1j*t*f)*(Y.T@y))
                    assert abs(np.vdot(chi,S@phi)-np.sum(same[1]*np.exp(1j*t*same[0])))<1.e-11
            out.append((4*c2,calc(z),4*abs(c1-c2)))
        checks.append(dict(Emax=Emax if width else None,width=width,pair=pair,
                           transverse=float(np.mean(out,axis=0)[0]),z2=float(np.mean(out,axis=0)[1]),
                           error=float(np.max(out,axis=0)[2])))
    return checks

if __name__=='__main__':
    count,ratio=check_algebra()
    err=check_kernel()
    assert err<1.e-13
    data=dict(integer_pairs=count,min_sv_ratio=ratio,kernel_error=err,N=8,R=2,
              A=test(8,2,4),B=test(8,2,2))
    data['comparison']=[y['transverse']-x['transverse']-x['z2'] for x,y in zip(data['A'],data['B'])]
    result=json.dumps(data,indent=2)
    (HERE/'checks.json').write_text(result+'\n',encoding='utf8')
    print(result)
