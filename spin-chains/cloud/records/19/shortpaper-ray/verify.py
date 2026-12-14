"""Rational proofs and a numerical comparison across the original nine trajectories."""
import csv
import sys
from fractions import Fraction as Q
from pathlib import Path
base = Path(__file__).resolve().parents[1]
here = Path(__file__).resolve().parent
src = base / 'new-round' / 'entropy'
sys.path.insert(0, str(src))
from xxx_certificate import sqrt_bounds, entropy_at, increasing_entropy, log_bounds, LOG2, decimal_outward
def read(n):
    with (src / f'outer_{n}.csv').open() as stream:
        return {
            (Q(row['time']), int(row['d'])): tuple(Q(row[name]) for name in
                ('mixed_lo', 'mixed_hi', 'axial2_lo', 'axial2_hi'))
            for row in csv.DictReader(stream)
        }

def cap_gap(q):
    hq = entropy_at(q)
    s0,s1 = sqrt_bounds(3*q*(1-q))
    hb = increasing_entropy(Q(1,4)+(q+s0)/2, Q(1,4)+(q+s1)/2)
    return LOG2[0]-hq[1]-hb[1],LOG2[1]-hq[0]-hb[0]

def certify_constants():
    lo,hi=Q('0.0094051379304'),Q('0.0094051379305')
    assert cap_gap(lo)[0]>0 and cap_gap(hi)[1]<0
    # c^3 = (9/32) log(q*)^2
    lower=Q(9,32)*log_bounds(hi)[1]**2; upper=Q(9,32)*log_bounds(lo)[0]**2
    assert Q('1.829609069')**3 < lower <= upper < Q('1.829609071')**3
    print("q*: (0.0094051379304,0.0094051379305), c*: (1.829609069,1.829609071)")

def witness(boxes):
    n = len(boxes)
    ave = sum(v[0] for v in boxes)/n
    dirichlet = sum(max(abs(v[0]-w[1]), abs(v[1]-w[0]))**2 for v,w in zip(boxes,boxes[1:]))
    C = Q((n-1)*(2*n-1),6*n)
    return ave,dirichlet,ave-Q(1,40)-10*C*dirichlet

def band(t0,t1):
    # Enclose all sites visited over entire temporal interval; skip single-site shells.
    return [d for d in range(3,30) if (2*d+1)**2>=4*t0 and (2*d+1)**2<=16*t1]

def genuine_box(a,b,z):
    return ((a[0]-b[1]-z[1])/4,(a[1]-b[0]-z[0])/4)

def certify_nodes():
    aa,bb=read(2),read(4)
    t=Q(265,16);ds=band(t,t);rows=[]
    for d in ds:
        a=aa[t,d];b=bb[t,d]
        rows.append(genuine_box(a[:2],b[:2],b[2:]))
    ave,D,val=witness(rows)
    print("theta=265/16, sites",ds,"mean>=",decimal_outward(ave),"D<=",decimal_outward(D,True),"L>=",decimal_outward(val))
    assert val>Q(4797,1000000)
    # m'_j is bounded by sqrt(2 p_A (1-p_A)) + sqrt(2 p_B (1-p_B)) < 4/3.
    # This follows from the variance bound on the commutator with a centered
    # two-copy observable of operator norm 1/2, for each preparation.
    assert sqrt_bounds(Q(1,2))[1]+sqrt_bounds(Q(3,8))[1]<Q(4,3)
    delta=Q(1,1024)
    assert band(t-delta,t+delta)==ds
    expanded=[(a-Q(4,3)*delta,b+Q(4,3)*delta) for a,b in rows]
    ave,D,value=witness(expanded)
    print("uniform dt +/- 1/1024, L>=",decimal_outward(value))
    assert value>0
    with (here/'rigorous_shell_cells.csv').open('w') as ff:
        w=csv.writer(ff);w.writerow(['left_theta','right_theta','first_site','last_site','linear_lower'])
        w.writerow([t-delta,t+delta,ds[0],ds[-1],decimal_outward(value)])

def trajectories():
    import pandas as pd
    import numpy as np
    out=[]
    for f in sorted((base/'horizon-front').glob('*_p50.csv.gz')):
        bfile=f.with_name(f.name.replace('p50','p25'))
        a,b=(pd.read_csv(x).set_index(['theta','d']).sort_index() for x in (f,bfile))
        def det(x):
            return x.small_eigenvalue*(1-x.small_eigenvalue)
        m=det(a)+b.occupation*(1-b.occupation)-det(b)-.25
        for t,u in m.groupby(level=0):
            if t<50: continue
            u=u.droplevel(0)
            ds=[d for d in u.index if 4*t<=(2*d+1)**2<=16*t]
            x=u.loc[ds]
            n=len(ds)
            amp=x.mean();D=np.sum(np.diff(x)**2);C=(n-1)*(2*n-1)/(6*n)
            linear=amp-1/40-10*C*D
            out.append((f.name.split('_p50.')[0], t,ds[0],ds[-1],amp,D,linear))
    df=pd.DataFrame(out,columns='mode theta first last mean spatial_roughness linear'.split())
    df.to_csv(here/'numerical_shells.csv.gz',index=False)
    for t in [50,200,800]:
        x=df[df.theta==t]; print(t,len(x),x['first'].min(),x['last'].max(),x.linear.min(),x.linear.max())
    for t in [50,100,500]:
        x=df[df.theta>=t];print('t>=',t,len(x),x.linear.min())
if __name__=='__main__':
    certify_constants();certify_nodes();trajectories()
