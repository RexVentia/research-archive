"""Enclose the three exact crossing times using the certified piecewise derivative."""
from pathlib import Path
from fractions import Fraction as F
import sys,csv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'entropy'))
from fast_entropy import H
from xxx_certificate import sqrt_bounds,decimal_outward
def data(name):
    with (here/'entropy'/name).open() as f:return list(csv.DictReader(f))
def ent(m):
    a,b=m
    return H((1-sqrt_bounds(1-a)[1])/2)[0],H((1-sqrt_bounds(1-b)[0])/2)[1]
def delta(r):
    a,b=map(F,(r['axial2_lo'],r['axial2_hi']))
    sa,sb=ent((1-b,1-a));ta,tb=ent(tuple(map(F,(r['mixed_lo'],r['mixed_hi']))))
    return sa-tb,sb-ta
a,b=[{F(r['time']):delta(r) for r in data(f'root_nodes_{k}.csv')} for k in [2,4]]
gap={t:(a[t][0]-b[t][1],a[t][1]-b[t][0]) for t in a}
records=data('root_cells.csv')
def signpair(x,y,s):return (x,y) if s==1 else (-y,-x)
results=[]
for base,end,s,tl,tr in [(F(31,2),F(255,16),-1,251,253),
                         (F(133,8),F(137,8),1,267,271),
                         (F(145,8),F(149,8),-1,291,295)]:
    seg=[(F(r['from_theta']),F(r['to_theta']),*signpair(F(r['lower']),F(r['upper']),s))
         for r in records if r['quantity']=='derivative'
         and base<=F(r['from_theta'])<F(r['to_theta'])<=end]
    assert seg[0][0]==base and seg[-1][1]==end and all(row[2]>0 for row in seg)
    assert all(l[1]==r[0] for l,r in zip(seg,seg[1:]))
    def primitive(t):
        ans=[F(0),F(0)]
        for l,r,g,h in seg:
            v=max(0,min(t,r)-l);ans[0]+=g*v;ans[1]+=h*v
        return ans
    anchors=[(t,*signpair(*g,s),*primitive(t)) for t,g in gap.items() if base<=t<=end]
    def function(t):
        pa,pb=primitive(t); lows=[]; highs=[]
        for j,y,z,ja,jb in anchors:
            if j<=t:lows.append(y+pa-ja);highs.append(z+pb-jb)
            else:lows.append(y+pb-jb);highs.append(z+pa-ja)
        assert max(lows)<=min(highs)
        return max(lows),min(highs)
    finer=[]
    for side in (0,1):
        l,r=F(tl,16),F(tr,16)
        for j in range(26):
            mid=(l+r)/2;low,high=function(mid)
            if (high<0 if side==0 else low<=0): l=mid
            else:r=mid
        finer.append(l if side==0 else r)
    location=data('root_locations.csv')[len(results)]
    assert (F(location['G_upper_at_lo'])<0<F(location['G_lower_at_hi'])
            if s==1 else F(location['G_upper_at_hi'])<0<F(location['G_lower_at_lo']))
    results.append([max(finer[0],F(location['theta_lo'])),min(finer[1],F(location['theta_hi']))])
with (here/'crossing_times.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['root','lower','upper'])
    for i,(l,r) in enumerate(results,1):w.writerow([i,decimal_outward(l,False,7),decimal_outward(r,True,7)])
time_low=results[1][0]-results[0][1]+20-results[2][1]
time_hi=results[1][1]-results[0][0]+20-results[2][0]
print('duration at outermost d=9',decimal_outward(time_low,False,6),decimal_outward(time_hi,True,6))
