"""Read archived original-protocol simulations and evaluate a single shared time window per site."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
front=root/'horizon-front'
if not front.exists():front=root.parent/'horizon-front'
rows=[]
for first in sorted(front.glob('D*_p50.csv*')):
    if first.suffix not in ['.gz','.csv']: continue
    name=first.name.split('_p50')[0]
    last=first.with_name(first.name.replace('_p50','_p25'))
    def load(path):
        return pd.read_csv(path,on_bad_lines='skip').dropna().drop_duplicates(['theta','d'])
    a,b=load(first),load(last)
    data=a.merge(b,on=['theta','d'],suffixes=('A','B'))
    for tag in ('A','B'):
        y=data['occupation'+tag]
        lam=data['small_eigenvalue'+tag]
        data['det'+tag]=lam*(1-lam)
        data['u'+tag]=y*(1-y)-data['det'+tag]
    data['W']=data.uB-data.uA
    data['L']=data.detA+data.uB-.25
    data['D']=data.asymmetryA-data.asymmetryB
    for d in (6,12,16,20,24,28,30,32,34,36):
        lo=d*d/2;hi=3*d*d/4;mid=(lo+hi)/2
        f=data[data.d==d].sort_values('theta')
        if f.theta.min()>lo or f.theta.max()<hi:continue
        t=np.unique(np.r_[lo,mid,hi,f.theta[(f.theta>lo)&(f.theta<hi)].to_numpy()])
        w=(1-abs(t-mid)/(mid-lo))/(mid-lo)
        vals=[np.trapezoid(w*np.interp(t,f.theta,f[j]),t) for j in ('W','L','D')]
        rows.append([name,d,lo,hi,*vals])
out=pd.DataFrame(rows,columns=['mode','d','time_lower','time_upper','coherence_witness','Bell_witness','G_mean'])
out.to_csv(root/'original_d2_windows.csv',index=False)
print(out[(out.d.isin([24,32,36]))&(out['mode'].str.startswith(('D12','D16','D20','D24')))].round(4).to_string(index=False))
