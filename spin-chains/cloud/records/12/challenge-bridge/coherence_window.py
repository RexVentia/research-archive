"""Evaluate a population- and entropy-free one-site sign witness. TEBD is diagnostic only."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.special import entr
import csv
s=Path(__file__).resolve().parent
def entropy(x):
    return entr(x)+entr(1-x)
def fields(u,v):
    upper=entropy((1-np.sqrt(np.maximum(0,1-4*u)))/2)
    lower=np.log(2)-entropy(.5+np.sqrt(v))
    return upper-lower
def read(label):
    data=pd.read_csv(s/'window_samples.csv.gz')
    sub=data[data['run']==label]
    return sub.set_index(['theta','d'])[['uA','uB','zA','zB']].sort_index()

runs=['N144_D16_step8','N144_D24_step12','N260_D16_step6','N260_D24_step8']
rows=[]
for label in runs:
    table=read(label)
    for d in range(2,31):
        a=d*d/2;b=3*d*d/4
        if d not in table.index.get_level_values('d'):continue
        df=table.xs(d,level='d')
        if df.index.min()>a or df.index.max()<b:continue
        # Integration by a symmetric triangular time kernel centered at 5d²/8;
        # half-width d²/8. Interpolate at bounds and apex. Irregular grids permitted.
        c=(a+b)/2
        nodes=np.unique(np.r_[df.index[(df.index>=a)&(df.index<=b)].to_numpy(),a,b,c])
        weight=np.maximum(0,1-abs(nodes-c)/(c-a))/(c-a)
        U,V=[np.trapezoid(weight*np.interp(nodes,df.index,df[n]),nodes) for n in ('uA','uB')]
        zA,zB=df.zA,df.zB
        longitudinal=np.trapezoid(weight*np.interp(nodes,df.index,zB*(1-zB)-zA*(1-zA)),nodes)
        rows.append((label,d,a,b,U,V,fields(U,V),longitudinal,V-U-longitudinal))
with (s/'coherence_window.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(('finite_chain_and_sweep','distance','time_lo','time_hi','mean_A_coherence_squared','mean_B_coherence_squared','upper_bound_from_sampled_window_nats','longitudinal_variance_contribution','determinant_contribution'));w.writerows(rows)
for row in rows:
    if row[0]==runs[-1]:
        print(row[1],*(f'{v:.4f}' for v in row[4:]))
