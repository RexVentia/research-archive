"""Finite chain test of Duhamel interference. Site zero is the highest bit."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import json
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import simpson
here=Path(__file__).resolve().parent
def K(n):
    a=np.arange(2**n)
    h=sp.diags((a>>(n-1)).astype(float),format='csr')
    for i in range(n-1):
        b=a^((((a>>i)^(a>>(i+1)))&1)*(3<<i))
        h=h+.5*(sp.eye(len(a))-sp.csr_matrix((np.ones(len(a)),(a,b)),shape=h.shape))
    h.eliminate_zeros()
    return h
def take(x,n,i,j):
    a=x.reshape([2]*n)
    z=np.moveaxis(a,[i,j],[0,1])
    return ((z[0,1]-z[1,0])/np.sqrt(2)).ravel()
def h(x,n,j):
    a=x.reshape([2]*n)
    return .5*(a-a.swapaxes(j,j+1)).ravel()
def check_tree():
    rng=np.random.default_rng(1202)
    count=0
    for n in range(3,12):
        x=rng.normal(size=2**n)+1j*rng.normal(size=2**n)
        x/=np.linalg.norm(x)
        for i in range(n):
            for y in range(i+1,n):
                for z in range(y+1,n):
                    a=take(x,n,i,y).reshape([2]*(n-2))
                    b=take(x,n,y,z).reshape(a.shape)
                    c=np.moveaxis(a,z-2,y-1)+np.moveaxis(b,i,y-1)
                    assert np.linalg.norm(c.ravel()-take(x,n,i,z))<1e-13
                    count+=1
    return count
def run(n,j,full=False):
    # Position blocks are ordered 0,...,n-2. The finite right endpoint has no nested source.
    k=j+.5
    lo,hi=(k/2.05)**2,(k/1.85)**2
    tau=k**(2/3)
    assert tau<lo and j+2<n
    H=K(n); rem=K(n-2)
    N=H.shape[0]; M=N//4; J=(n-1)*M
    D=sp.diags([-.5*np.ones(n-2),np.ones(n-1),-.5*np.ones(n-2)],[-1,0,1])
    A=sp.kron(D,sp.eye(M),format='csr')+sp.kron(sp.eye(n-1),rem,format='csr')
    # S_0=n_0 g_0+<10|psi>/sqrt(2).
    ii=np.arange(M); src=sp.csr_matrix((np.ones(M)/np.sqrt(2),(ii,ii+np.where(ii>=M//2,M,2*M))),shape=(J,N))
    mat=[[H,None,None],[None,A,None],[-src,None,A]]
    if full:
        # Compute the independent four-site sum by explicit sparse contractions.
        entries=[sp.csr_matrix((M,N))]
        for m in range(1,n-2):
            low=n-2-m
            r=(ii>>low)<<(low+2)|(ii&((1<<low)-1))
            s=r+(1<<low); t=r+(2<<low)
            d=sp.csr_matrix((np.r_[np.ones(M),-np.ones(M)]/np.sqrt(2),(np.tile(ii,2),np.r_[s,t])),shape=(M,N))
            a=n-2-m-1
            flip=ii^((((ii>>a)^(ii>>(a+1)))&1)*(3<<a))
            entries.append(.5*(d-d[flip]))
        entries.append(sp.csr_matrix((M,N)))
        mat=[row+[None] for row in mat]+[[-sp.vstack(entries),None,None,A]]
    mat=(-1j*sp.bmat(mat,format='csr'))
    phi=expm_multiply(-1j*tau*H,np.ones(N,dtype=complex)/np.sqrt(N))
    g=np.concatenate([take(phi,n,i,i+1) for i in range(n-1)])
    ini=np.r_[phi,g,np.zeros(J*(1+int(full)),complex)]
    init=expm_multiply(mat*(lo-tau),ini)
    z=expm_multiply(mat,init,start=0,stop=hi-lo,num=17,endpoint=True)
    values=[]; err=0
    def mode(u):return (u[j*M:(j+1)*M]+u[(j+1)*M:(j+2)*M])/2
    for state in z:
        x=state[:N]
        total=(take(x,n,j,j+1)+take(x,n,j+1,j+2))/2
        assert np.linalg.norm(total-take(x,n,j,j+2)/2)<1e-13
        early=mode(state[N:N+J])
        boundary=mode(state[N+J:N+2*J])
        bulk=total-early-boundary
        if full:err=max(err,np.linalg.norm(bulk-mode(state[N+2*J:])))
        gram=np.array([early,boundary,bulk])
        m=(gram.conj()@gram.T).real
        assert abs(m.sum()-np.vdot(total,total).real)<1e-12
        values.append([*m.diagonal(),2*m[0,1],2*m[0,2],2*m[1,2],m.sum()])
    assert err<2e-11
    integral=lambda a:simpson(a,dx=(hi-lo)/(len(a)-1),axis=0)/np.log(k)
    f=integral(values); coarse=integral(values[::2])
    keys='early boundary bulk early_boundary early_bulk boundary_bulk total'.split()
    return dict(n=n,j=j,independent_bulk=full,**dict(zip(keys,np.round(f,9).tolist())),
                quadrature_change=round(float(max(abs(f-coarse))),10))
if __name__=='__main__':
    rows=[]
    for n,j,full in [(9,4,True),(11,4,True),(13,4,False),(11,5,False),(13,5,False)]:
        rows.append(run(n,j,full));print(rows[-1],flush=True)
    out=dict(three_site_cases=check_tree(),normalized_by='log(j+1/2)',tau='(j+1/2)^(2/3)',windows=rows)
    (here/'checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
