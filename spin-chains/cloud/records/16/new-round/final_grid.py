"""Common-time sign test, using every previous parameter run that reaches time 1000."""
from pathlib import Path
import pandas as pd
here=Path(__file__).resolve().parent
root=here.parent/'horizon-front'
curves=[]
for first in sorted(root.glob('*p50.csv.gz')):
    a,b=[pd.read_csv(f).set_index(['theta','d']).asymmetry for f in
         (first, first.with_name(first.name.replace('p50','p25')))]
    gap=(a-b).dropna()
    if gap.index.get_level_values('theta').max()>=1000:
        curves.append(gap.rename(first.name.split('_p50')[0]))
grid=pd.concat(curves,axis=1).dropna()
assert len(curves)==7
def common(f):
    w=f.max(axis=1)
    picked=w.idxmin()
    g=f.loc[picked]
    return pd.Series({'theta':picked[0], 'lower_across_runs':g.min(),
                      'upper_across_runs':g.max()})
data=grid.groupby(level='d').apply(common)
data.to_csv(here/'grid-to-1000.csv')
prefix=next((d-1 for d in range(1,101) if data.loc[d,'upper_across_runs']>=-.02),100)
print('consecutive prefix at -0.02 nat', prefix)
print(data.loc[[77,prefix,prefix+1,90]].to_string())
