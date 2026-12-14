"""Diagnostic averages from the archived finite-chain finite-step simulation."""
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
here=Path(__file__).resolve().parent
path=here.parents[1]/'previous-files'/'Boundary_Quench_Evidence.zip'
ans=[]
with ZipFile(path) as archive:
    for label in (25,50):
        with archive.open(f'retry-numerics/N260_D24_step8_p{label}.csv') as f:
            original=pd.read_csv(f)
        original=original[original.d<=5].copy()
        original['m']=1-(1-2*original.occupation)**2-4*original.coherence_abs**2
        for lo,hi in ((20,60),(60,100),(100,150),(150,210)):
            selected=original[(original.theta>lo)&(original.theta<=hi)]
            for site in (0,1,2,5):
                q=selected[selected.d==site]
                ans.append(dict(p=label/100,start=lo,end=hi,d=site,mean_occupation=q.occupation.mean(),mean_impurity=q.m.mean(),mean_asymmetry=q.asymmetry.mean()))
df=pd.DataFrame(ans)
df.to_csv(here/'fixed-site-windows.csv',index=False)
print(df[df.d==0].to_string(index=False))
