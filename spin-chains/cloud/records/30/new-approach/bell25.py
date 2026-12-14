"""Replay the original d=25 singlet threshold question at t=119.5, with both absolute margins."""
from pathlib import Path
import csv,sys
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'new25-run'))
from confirm import branch,calculate,core,volume
from bell_sites import mixed_coord
t=F(239,2);d=25
a,b=branch('28',2),branch(100,1)
row=a[0][t]
e=a[1](row,t)
c0=mixed_coord(row,d,e)[0]
v=volume(114,d,t,2)
# det rho=(1-|r|²)/4 changes by at most the ordinary qubit trace distance.
lower=c0*c0/4-v
gap=calculate(a,b,t,d,F(1,1024),900)
later,rr=branch(100,2)
e2=rr(later[t],t)
lo2=mixed_coord(later[t],d,e2)[0]**2/4-v
with (Path(__file__).parent/'bell25.csv').open('w') as f:
 w=csv.writer(f)
 w.writerow(['t','d','A_det_lower_S28','A_det_lower_S30','old_sufficient_threshold','time_halfwidth','G_lower','G_upper','A_radius_S28','A_radius_S30','volume_A'])
 w.writerow([str(t),d,core.outward(lower,False,10**12),core.outward(lo2,False,10**12),'.0376',*gap[2:5],core.outward(e,True,10**12),core.outward(e2,True,10**12),core.outward(v,True,10**12)])
print('D lower bounds',float(lower),float(lo2),'original signed gap',*gap[:5],flush=True)
