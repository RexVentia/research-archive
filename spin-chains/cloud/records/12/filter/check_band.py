"""Independent dense check of the two-copy Bohr-frequency filter on a small open chain."""
from pathlib import Path
import csv
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad

N=7
SITE=4
t0=5*SITE**2/8
L=SITE**2/8
D=1<<N
H=np.diag([(mask&1)*1.0 for mask in range(D)])
for mask in range(D):
    for j in range(N-1):
        if ((mask>>j)^(mask>>(j+1)))&1:
            H[mask,mask]+=.5
            H[mask^(3<<j),mask]-=.5
mag=[]
for p in [.25,.5]:
    vec=np.array([p**(m.bit_count()/2)*(1-p)**((N-m.bit_count())/2) for m in range(D)])
    # Diagonalize each fixed charge sector. S+ connects neighboring sectors only.
    Es=[]; coeff=[]
    for n in range(N+1):
        ids=np.array([m for m in range(D) if m.bit_count()==n])
        e,V=eigh(H[np.ix_(ids,ids)])
        v=V.T@vec[ids]
        if n>0:
            idx={m:i for i,m in enumerate(prev)}
            op=np.zeros((len(prev),len(ids)))
            for i,m in enumerate(ids):
                if m&(1<<SITE): op[idx[m^(1<<SITE)],i]=1
            C=(v0[:,None]*v[None,:])*(V0.T@op@V)
            g=e0[:,None]-e[None,:]
            cut=(np.abs(C)>1e-15)
            Es.extend(g[cut]);coeff.extend(C[cut])
        prev,e0,V0,v0=ids,e,V,v
    mag.append((np.asarray(Es),np.asarray(coeff)))

def u(t,g,r):
    return abs(np.dot(r,np.exp(1j*t*g)))**2

def sum_band(lam,g,r):
    ds=g[:,None]-g[None,:]
    phase=np.cos(t0*ds)*np.sinc(ds*L/(2*np.pi))**2
    if lam is not None:
        f=np.abs(ds)*(L/lam)
        multip=np.where(f<=2,(1-f/2)*np.cos(np.pi*f/2)+np.sin(np.pi*f/2)/np.pi,0.)
        phase*=multip
    return r@(phase@r)

F=lambda t: (u(t,*mag[0])-u(t,*mag[1]))*(1-abs(t-t0)/L)/L
real=sum(quad(F,a,b,epsabs=1e-11)[0] for a,b in [(t0-L,t0),(t0,t0+L)])
spec=sum_band(None,*mag[0])-sum_band(None,*mag[1])
assert abs(spec-real)<1e-11
rows=[]
for lam in [.5,1,2,4,8,16,32]:
    filt=sum_band(lam,*mag[0])-sum_band(lam,*mag[1])
    bound=np.pi**2/(8*lam**2)
    assert abs(real-filt) < bound
    rows.append((lam,2*lam/L,real,spec,filt,abs(real-filt),bound))
out=Path(__file__).with_name('small_chain_band.csv')
with out.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['Lambda','bandwidth','continuous_W','spectral_W','filtered_Q','absolute_filter_error','analytic_bound']);w.writerows(rows)
print('N,d',N,SITE,'quadrature/spectral discrepancy',abs(real-spec))
