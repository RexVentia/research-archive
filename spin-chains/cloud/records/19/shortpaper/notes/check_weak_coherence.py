"""Evaluate sharp, occupation-uniform one-site bounds on the archived late snapshots."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import entr
root=Path(__file__).resolve().parents[2]
dest=Path(__file__).resolve().parent
def limits(table):
    v=table.occupation.to_numpy()*(1-table.occupation.to_numpy())
    small=table.small_eigenvalue.to_numpy()
    u=v-small*(1-small)
    assert (v>=u-1e-12).all() and (u>0).all()
    def slope(x):
        r=np.sqrt(np.clip(1-4*x,0,1))
        z=2*x/(1+r)
        out=np.full_like(x,2.)
        m=r>1e-8
        out[m]=(np.log1p(-z[m])-np.log(z[m]))/r[m]
        return out
    q=u*slope(v)
    z=2*u/(1+np.sqrt(1-4*u))
    factor=(entr(z)+entr(1-z))/(u*slope(u))
    return q,q*factor
rows=[]
for af in sorted((root/'horizon-front').glob('*_p50.csv.gz')):
    bf=af.with_name(af.name.replace('_p50','_p25'))
    A,B=[pd.read_csv(f).query('400 <= theta <= 800 and d <= 3').set_index(['theta','d']).sort_index() for f in (af,bf)]
    assert A.index.equals(B.index)
    if not len(A):continue
    al,ah=limits(A);bl,bh=limits(B);real=A.asymmetry-B.asymmetry
    assert (real>=al-bh-1e-10).all() and (real<=ah-bl+1e-10).all()
    for d in A.index.unique('d'):
        sel=A.index.get_level_values('d')==d
        rows.append((af.name.split('_p50')[0],d,sel.sum(),((ah-bl<0)&sel).sum(),((al-bh>0)&sel).sum(),((real<0)&sel).sum()))
df=pd.DataFrame(rows,columns='run d n upper_negative lower_positive actual_negative'.split())
df.to_csv(dest/'weak-contrast.csv',index=False)
print(df.groupby('d')[df.columns[2:].tolist()].sum().to_string())
