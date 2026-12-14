"""Prove a strictly negative gap throughout the continuous finite observation region.
Reuses outward-rounded rows in moments_{2,4}.csv."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import csv
from energy_moments import derivative_bound
from xxx_certificate import sqrt_bounds, decimal_outward
from fast_entropy import increasing_entropy
from certify_ray_mean import const,gamma,LOG2
here=Path(__file__).resolve().parent
nodes=tuple(F(k,8) for k in (1,3,5,7))
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b): c[i+j]+=u*v
    return c
def lagrange(i):
    a=[F(1)]
    for j in range(4):
        if i!=j:a=mul(a,[-nodes[j]/(nodes[i]-nodes[j]),1/(nodes[i]-nodes[j])])
    return a
def bernstein(a,x,h):
    """Bernstein coefficients on [x,x+h], obtained via ordinary shifted powers."""
    shifted=[sum(a[j]*comb(j,k)*x**(j-k)*h**k for j in range(k,4)) for k in range(4)]
    return [sum(shifted[k]*F(comb(r,k),comb(3,k)) for k in range(r+1)) for r in range(4)]
@lru_cache(None)
def coeffs(c):
    return [bernstein(lagrange(i),F(c,8),F(1,8)) for i in range(4)]
def interpolation(inputs,c,rem):
    M=coeffs(c);out=[]
    for j in range(4):
        lo=sum(min(v*M[i][j] for v in inputs[i]) for i in range(4))
        hi=sum(max(v*M[i][j] for v in inputs[i]) for i in range(4))
        out.append((lo,hi))
    return max(0,min(a for a,b in out)-rem),min(1,max(b for a,b in out)+rem)
def entropy_impurity(v):
    """Entropy as a function of m=4 det rho in [0,1]."""
    a,b=v
    _,rmax=sqrt_bounds(1-a);rmin,_=sqrt_bounds(1-b)
    return increasing_entropy(max(0,(1-rmax)/2),min(F(1,2),(1-rmin)/2))
def read(n):
    with (here/f'moments_{n}.csv').open() as f:
        return {(F(r['time']),int(r['d'])):tuple(F(r[k]) for k in ('mixed_lo','mixed_hi','axial2_lo','axial2_hi')) for r in csv.DictReader(f)}
def run():
    tables=read(2),read(4)
    energies=[derivative_bound(p) for p in (F(1,2),F(1,4))]
    rem=[x*F(105,4096)*F(1,2)**4/24 for x in energies]
    wweights=[F(k,48) for k in (13,11,11,13)]
    wrem=(4*LOG2[1]*energies[0]+4*gamma[1]*energies[1])*F(17,1572864)
    out=[];wfinal=[]
    for ray,low in ((F(5,4),4),(F(3,2),5)):
        ws=[];controls=[]
        for j in range(16):
            start=F(12)+F(j,2);site=low+(start>=16)
            rr=[[table[start+x/2,site] for x in nodes] for table in tables]
            s=F(0)
            for i,w in enumerate(wweights):
                am,_,az,_=rr[0][i];_,bh,_,bv=rr[1][i]
                s+=w*(const[1]-LOG2[0]*am+gamma[1]*bh-az/2+LOG2[1]*bv)
            ws.append(s)
            for c in range(8):
                vals=[]
                for rows,err in zip(rr,rem):
                    m=interpolation([r[:2] for r in rows],c,4*err)
                    z=interpolation([r[2:] for r in rows],c,2*err)
                    S=entropy_impurity(m);D=entropy_impurity((1-z[1],1-z[0]))
                    vals.append((D[0]-S[1],D[1]-S[0]))
                lo,hi=vals[0][0]-vals[1][1],vals[0][1]-vals[1][0]
                t=start+F(c,16);controls.append((lo,hi))
                out.append((ray,t,t+F(1,16),site,decimal_outward(lo),decimal_outward(hi,True)))
        upper=max(k[1] for k in controls)
        mean=sum(k[1] for k in controls)/len(controls)
        meanlo=sum(k[0] for k in controls)/len(controls)
        w=sum(ws)/len(ws)+wrem
        assert upper<0 and mean<0 and w<0
        wfinal.append((ray,decimal_outward(upper,True),decimal_outward(meanlo),decimal_outward(mean,True),decimal_outward(w,True),decimal_outward(wrem,True)))
        print('lambda, uniform G upper, mean G enclosure, mean W upper, open-cubic W error',*wfinal[-1],flush=True)
    for file,header,data in [('fan_cells.csv',('lambda','from_theta','to_theta','site','G_lower','G_upper'),out),('fan_summary.csv',('lambda','max_G_upper','mean_G_lower','mean_G_upper','mean_W_upper','mean_W_quadrature_error'),wfinal)]:
        with (here/file).open('w',newline='') as f:
            w=csv.writer(f);w.writerow(header);w.writerows(data)
if __name__=='__main__': run()
