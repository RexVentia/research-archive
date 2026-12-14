"""Two-magnon endpoint-return checks. Run with Python and numpy/scipy.
Theta is physical exchange time for h=(I-SWAP)/2. t is its half for V=2.
No output in this program is used as a proof of the late-time signs.
"""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import csv
import numpy as np
from scipy.special import j0,j1
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

def spectral_parts(t, V, N):
    q=(np.arange(N)+0.5)*np.pi/N
    cosq=np.cos(q)
    sinq2=np.sin(q)**2
    K=(np.arange(N)+0.5)*np.pi/N
    a=2*np.cos(K/2)
    out=0j
    for block in np.array_split(a, max(1,N//24)):
        b=block[:,None]
        # Positive, equivalent to V*V+b*b-2*V*b*cosq without cancellation.
        weight=b*b*sinq2/((V-b)**2+4*V*b*np.sin(q/2)**2)
        # The continuum mass at r=1 is a^2/V^2. Subtract the q=0 phase
        # to resolve the narrow endpoint peak at V=2, K near zero.
        edge_phase=np.exp(-2j*t*b)
        phase_change=edge_phase*np.expm1(2j*t*b*(1-cosq))
        out+=np.sum(2*weight*phase_change)+N*np.sum((b/V)**2*edge_phase)
    scatter=out/N**2
    z=2*t/V
    pair=np.exp(-1j*t*(V+2/V))*((1-2/V**2)*j0(z)+1j*2/V**2*j1(z))
    return pair,scatter

@lru_cache(maxsize=None)
def finite_model(V,N):
    pairs=list(combinations(range(N),2))
    index={s:j for j,s in enumerate(pairs)}
    rows=[];cols=[];values=[]
    for j,(x,y) in enumerate(pairs):
        if y==x+1:
            rows.append(j);cols.append(j);values.append(V)
        for s in ((x-1,y),(x+1,y),(x,y-1),(x,y+1)):
            if s in index:
                rows.append(index[s]);cols.append(j);values.append(1)
    H=coo_matrix((values,(rows,cols)),shape=(len(pairs),)*2).tocsr()
    start=index[(N//2-1,N//2)]
    vec=np.zeros(len(pairs));vec[start]=1
    return H,start,vec

def check():
    dest=Path(__file__).parent
    with (dest/'numerical_check.csv').open('w') as f:
        w=csv.writer(f); w.writerow(('V','t','N_grid','return_probability','leading_prediction','ratio','quadrature_x_change'))
        for V in (2,3):
            for t in (8,16,32,64,128,256):
                N=int(5*t+100)
                def calc(n):
                    b,c=spectral_parts(t,V,n)
                    return abs(b+c)**2
                x0=calc(N)
                x=calc(2*N)
                phase=2*t/V-np.pi/4
                leading=V/(np.pi*t)*((1-2/V**2)**2*np.cos(phase)**2+(2/V**2)**2*np.sin(phase)**2)
                w.writerow([V,t,2*N,x,leading,x/leading,abs(x-x0)])
    with (dest/'spectral_vs_finite.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('V','t','N_sites','x_finite','x_spectral','abs_error'))
        for V in (2,3):
            H,j,vec=finite_model(V,65)
            for t in (0,1,2.5,5):
                val=abs(expm_multiply(-1j*t*H,vec)[j])**2
                pair,scat=spectral_parts(t,V,1400)
                direct=abs(pair+scat)**2
                w.writerow([V,t,65,val,direct,abs(val-direct)])
                assert abs(val-direct)<1e-8
if __name__=='__main__':
    check()
