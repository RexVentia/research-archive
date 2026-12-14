"""High-precision check, with exact integer Taylor coefficients, for the two-spin collision tail."""
from itertools import combinations
from math import factorial
from pathlib import Path
import csv
import numpy as np
import mpmath as mp

def work(xs,ds,ts,order=150):
    n=max(xs)+order+2
    states=list(combinations(range(n),2));idx={a:i for i,a in enumerate(states)}
    # All relevant Taylor coefficients equal the infinite ones by finite range.
    gather={1:sorted(set([*ds,*xs])),2:sorted({(d,x) for d in ds for x in xs})}
    coeff={}
    for q in (1,2):
        codes=[(j,) for j in range(n)] if q==1 else states
        index={x:k for k,x in enumerate(codes)} if q==1 else idx
        sz=len(codes);diag=np.empty(sz,dtype=object)
        edges=[np.arange(sz,dtype=int) for _ in range(2*q)]
        for i,b in enumerate(codes):
            deg=0
            for a,pos in enumerate(b):
                for l,inc in enumerate((-1,1)):
                    dest=pos+inc
                    if dest<0 or dest>=n or dest in b:continue
                    new=list(b);new[a]=dest
                    edges[2*a+l][i]=index[tuple(new)]
                    deg+=1
            # A missing directed edge is represented by a self-loop below.
            diag[i]=2*q+int(0 in b)
        val=np.ones(sz,dtype=object)
        for x in gather[q]:
            coeff[(q,x)]=[]
        for k in range(order+1):
            for x in gather[q]:
                i=index[(x,) if q==1 else x]
                coeff[(q,x)].append(val[i])
            if k<order:
                new=diag*val
                for edge in edges:new-=val[edge]
                val=new
    return coeff

def enclose(t0,t1):
    # Taylor polynomial for J_n, n=0 or 1 at real z. The alternating
    # remainder has magnitude bounded by the first omitted term at |z|<=4.
    iv=mp.iv
    def J(n,z):
        val=iv.mpf(0)
        for k in range(111):
            val+=(-1)**k*(z/2)**(2*k+n)/(factorial(k)*factorial(k+n))
        eps=iv.mpf(2)**(222+n) / (factorial(111)*factorial(111+n))
        return val+iv.mpf([-1,1])*eps
    t=iv.mpf([t0,t1])
    assert J(1,iv.mpf(t0))>0 and J(1,iv.mpf(t1))<0
    assert J(0,t)-J(1,t)/t<0
    return t,J(0,t)

def rigorous():
    # A rational bracket of width 10^{-175}. Signs and nonzero derivative
    # are certified above; mpmath.besseljzero is not needed.
    lower=38317059702075123156144358863081607665645452742878019287622989899188393095190114702141128747574231267244747330972398596077082935393429507463756833072973507947354388612251605091
    def decimal_string(n):
        a=str(n)
        return a[0]+'.'+a[1:]
    iv=mp.iv
    iv.dps=210
    t,j0=enclose(decimal_string(lower),decimal_string(lower+1))
    xs=[8,16,24,32,40,48,56,64,72,80,88,96]
    order=200
    coeff=work(xs,[0],[],order)
    def total(q,key):
        # Taylor on 1- and 2-particle graphs, with max absolute row sum
        # <=2 and <=4 for K, respectively. t<4. Remainder bounded by a
        # geometric majorant starting at order+1.
        val=iv.mpc(0)
        for k,z in enumerate(coeff[(q,key)]):
            val+=int(z)*(-iv.j*t/2)**k/factorial(k)
        v=8*q
        eps=iv.mpf(v)**(order+1)/factorial(order+1)/(1-iv.mpf(v)/(order+2))
        s=iv.mpf([-1,1])*eps
        return val+iv.mpc(s,s)
    rows=[]
    for x in xs:
        h=total(2,(0,x))-total(1,0)*total(1,x)
        # F'=exp(-it)2J0(t)/t at the simple zero. Fix b=1/2, m=1.
        leading= -iv.mpf(1)/4 * iv.j**x * iv.exp(-2*iv.j*t) * 2*j0/t * t**(x+3)/(2**(x-1)*factorial(x+3))
        r=h/leading
        err=abs(r-1)
        # Rational outward enclosure to 5 decimal places verified directly.
        from math import floor,ceil
        def bounds(q):
            low=floor(float(q.a)*100000)-1
            high=ceil(float(q.b)*100000)+1
            assert iv.mpf(low)/100000<q and q<iv.mpf(high)/100000
            return (low,high)
        rows.append((x,*bounds(r.real),*bounds(r.imag),*bounds(err)))
    with Path(__file__).with_name('zero-mode-certified.csv').open('w',newline='') as stream:
        wr=csv.writer(stream)
        wr.writerow(('x','Re_lower_num','Re_upper_num','Im_lower_num','Im_upper_num','abs_err_lower_num','abs_err_upper_num'))
        wr.writerows(rows)
    print('denominator = 100000')
    for row in rows: print(row)
if __name__=='__main__':
    rigorous()
