"""Test a one-copy real-resolvent expansion against both 151-site trajectories.
Only the input data and time interpolation are approximate. All reported rows are diagnostics.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

HERE=Path(__file__).resolve().parent
a,b=2.3,2.7
h=b-a
alpha=a/h
C=a*b/h

def basis(s,N):
    y=np.exp(-h*s)
    n=np.arange(N)[:,None]
    # Classical shifted P_n^(1,alpha-1), norm under normalized Beta(alpha,2)
    norm2=alpha*(alpha+1)*(n+1)/((2*n+alpha+1)*(n+alpha))
    p=np.empty((N,len(s)))
    z=2*y-1
    p[0]=1
    if N>1:p[1]=((2-alpha)+(alpha+2)*z)/2
    for j in range(2,N):
        v=2*j+alpha
        p[j]=((v-1)*(v*(v-2)*z+1-(alpha-1)**2)*p[j-1]-
              2*j*(j+alpha-2)*v*p[j-2])/(2*j*(j+alpha)*(v-2))
    return p/np.sqrt(norm2)

def density(s):
    return C*np.exp(-a*s)*(-np.expm1(-h*s))

def tail(x):
    return C*(np.exp(-a*x)/a-np.exp(-b*x)/b)

def read(label,p):
    with (HERE.parent/'长链'/f'N151_{label}_p{p}.csv').open() as f:
        w=np.array([list(map(float,v)) for v in list(csv.reader(f))[1:]]).reshape(-1,81,8)
    assert np.all(w[:,:,1]==np.arange(81)) and np.all(w[:,:,0]==np.arange(len(w))[:,None]/2)
    return np.stack([2*w[:,:,3],-2*w[:,:,4],1-2*w[:,:,2]],axis=-1),w[:,:,7]

def samples(x,order):
    z,w=leggauss(order)
    return (x[:-1,None]+np.diff(x)[:,None]*(1+z)/2).ravel(),(np.diff(x)[:,None]*w/2).ravel()

def interp(x,t,arr):
    j=np.minimum((x/t[1]).astype(int),len(t)-2)
    f=((x-t[j])/t[1]).reshape(-1,*([1]*(arr.ndim-1)))
    return (1-f)*arr[j]+f*arr[j+1]

def rowset(label,R,A,B,E,order,Ns=(1,2,4,8,16,32,64,128,256,512)):
    t=np.arange(len(A))*.5/R**2
    T=t[-1]
    x,w=samples(t,order)
    q=w*density(x)
    tau=tail(T)
    assert abs(sum(q)+tau-1)<1.e-11
    def proj(v):
        return (basis_mat@v.reshape(len(x),-1)).reshape(len(basis_mat),R,-1)
    ar=interp(x,t,A[:,R:2*R])
    br=interp(x,t,B[:,R:2*R,:2])
    basis_mat=basis(x,max(Ns))*q
    ca,cb=proj(ar),proj(br)
    raw_a=q@np.sum(ar*ar,axis=(1,2))/R
    raw_b=q@np.sum(br*br,axis=(1,2))/R
    # A vanishing spatial weight outside [R-L,2R-1+L]; L=ceil(R/2).
    L=(R+1)//2
    e=interp(x,t,E[:,R-L:2*R-1+L].sum(axis=1))
    e0=q@e+.5*tau
    vtail=C*(np.exp(-(a-h)*T)/(a-h)-2*np.exp(-a*T)/a+np.exp(-b*T)/b)
    e1=(q*np.expm1(h*x))@e+.5*vtail
    local_e1=(q*np.expm1(h*x))@interp(x,t,E[:,R-1:2*R].sum(axis=1))+.5*vtail
    for n in Ns:
        pa=np.sum(ca[:n]**2)/R
        pb=np.sum(cb[:n]**2)/R
        assert pa<=raw_a+2e-10 and pb<=raw_b+2e-10
        eig=n*(n+alpha+1)
        spatial=2*R*np.sqrt(e1)*(4*np.sqrt(e0)+np.sqrt(2/L))/(h*np.sqrt(eig))
        temporal=16*R**3*local_e1/(h*h*eig)
        rem=min(spatial,temporal)
        # The two time supports are disjoint. The projected cross term is
        # minus the complementary cross term, much smaller near saturation.
        upper=min(1,pa+tau+2*np.sqrt(max(0,raw_a-pa)*tau)+rem)
        lower=max(0,pb-2*np.sqrt(max(0,raw_b-pb)*tau))
        guarded=lower-upper
        yield dict(run=label,R=R,n=n,missing=tau,time_A=raw_a,time_B=raw_b,
                   projected_A=pa,projected_B=pb,projected_difference=pb-pa,
                   finite_time_difference=raw_b-raw_a,energy_0=e0,energy_1=e1,
                   local_energy_1=local_e1,spatial=spatial,temporal=temporal,
                   estimated_remainder=rem,diagnostic_lower=guarded)

def run(label,order):
    A,E=read(label,2)
    B,_=read(label,1)
    assert len(A)==len(B)==361
    return [v for R in range(5,13) for v in rowset(label,R,A,B,E,order)]

if __name__=='__main__':
    import sys
    for label in sys.argv[1:] or ['D32_s4','D48_s8']:
        rows=run(label,48)
        other=run(label,68)
        err=max(abs(r[k]-v[k]) for r,v in zip(rows,other) for k in r if k!='run')
        print(label,'quadrature change',err)
        assert err<1.e-8
        with (HERE/f'modes_{label}.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(other)
        for r in other:
            if r['n']==512:
                print(r['R'],*[round(r[k],6) for k in ('finite_time_difference','energy_0','energy_1','estimated_remainder','diagnostic_lower')])
