"""Exploratory fixed-frequency holdout fits to the physical end site (angular frequencies)."""
from pathlib import Path
from zipfile import ZipFile
import pandas as pd,numpy as np
from scipy.signal import find_peaks
here=Path(__file__).resolve().parent
path=here.parents[1]/'previous-files'/'Boundary_Quench_Evidence.zip'
rows=[]
for run in ('N260_D24_step8','N260_D16_step6','N144_D24_step12'):
    for p in (25,50):
        with ZipFile(path) as z:
            d=pd.read_csv(z.open(f'retry-numerics/{run}_p{p}.csv'))
        d=d[(d.d==0)&(d.theta>=40)]
        t=d.theta.to_numpy();tmax=t.max()
        split=130 if tmax>150 else 78
        tr=t<=split;te=~tr
        for obs in ('occupation','asymmetry','coherence_abs'):
            y=d[obs].to_numpy()
            if obs=='coherence_abs': y=y*y
            base=np.column_stack((np.ones_like(t),1/t))
            for tag,freqs in [('baseline',()),('2/3',(2/3,)),('continuum-upper',(2,)),('2/3 2/15 8/15 4/3 2',(2/3,2/15,8/15,4/3,2)),('detuned +0.05',tuple(v+.05 for v in (2/3,2/15,8/15,4/3,2))),('detuned -0.05',tuple(v-.05 for v in (2/3,2/15,8/15,4/3,2)))]:
                X=base.copy()
                for om in freqs:
                    X=np.column_stack((X,np.cos(om*t)/t,np.sin(om*t)/t))
                coef=np.linalg.lstsq(X[tr],y[tr],rcond=None)[0]
                err=y[te]-X[te]@coef
                rows.append(dict(run=run,p=p/100,observable=obs,training=(40,split),test=(split,tmax),formula=tag,rmse=np.sqrt(np.mean(err**2))))
out=pd.DataFrame(rows)
out.to_csv(here/'frequency-holdout.csv',index=False)
print(out[(out.run=='N260_D24_step8')&(out.observable!='coherence_abs')].pivot(index=['p','observable'],columns='formula',values='rmse').round(7))
