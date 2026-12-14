"""All diagnostics are empirical. Outputs signed gaps as a compact portable CSV (plus a few summary tables)."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
w=Path(__file__).parent
modes=[(144,8,4),(144,16,4),(144,16,8),(144,24,12),(260,16,6),(260,24,8)]
def load(mode,p,cols):
    n,d,s=mode
    f=w/f'N{n}_D{d}_step{s}_p{p}.csv'
    df=pd.read_csv(f,usecols=['theta','d',*cols],on_bad_lines='skip')
    return df.dropna().drop_duplicates(['theta','d'],keep='first')
def gap(mode,cols=('asymmetry',)):
    frames=[load(mode,p,cols) for p in [50,25]]
    return (frames[0].pivot(index='theta',columns='d',values=cols[0])-frames[1].pivot(index='theta',columns='d',values=cols[0])).dropna()
def radii(g):
    out=[]
    for t,v in g.iterrows():
        u=v.to_numpy();mn=g.loc[:t].min().to_numpy()
        r=lambda v,h:int(np.flatnonzero(v<-h)[-1]) if np.min(v)<-h else -1
        out.append([t,int(np.argmin(u)),np.min(u),r(u,.02), r(mn,.005),r(mn,.02),r(mn,.05)])
    return pd.DataFrame(out,columns=['T','d_min','gap_min','inst02','ever005','ever02','ever05']).set_index('T')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');args=p.parse_args()
    gg={m:gap(m) for m in modes}
    def fixed_report():
        best=gg[modes[-1]];tab=radii(best)
        times=[20,30,50,80,100,108,120,150,180,200,210]
        print(tab.loc[tab.index.intersection(times)].to_string())
        print('at d zero, one, two, five, ten; signs can fail to settle in finite observation.')
        print(best.loc[best.index.intersection(times),[0,1,2,5,10]].round(4).to_string())
        if args.write:
            tab.to_csv(w/'best_radius.csv')
            best.to_csv(w/'best_gap.csv.gz',compression='gzip')
            uncertainty=[]
            for m,h in gg.items():
                g=h.dropna()
                vals=radii(g)
                vals.insert(0,'params',str(m))
                uncertainty.append(vals)
            pd.concat(uncertainty).to_csv(w/'radii_all.csv.gz',compression='gzip')
        print('sensitivity rows by T, current max |difference| and largest discrepancy in R0.02 since 20')
        for i,j in [(0,1),(1,2),(2,3),(3,5),(4,5)]:
            a,b=gg[modes[i]],gg[modes[j]]
            ind=a.index.intersection(b.index)
            cols=a.columns.intersection(b.columns)
            dx=(a.loc[ind,cols]-b.loc[ind,cols]).abs()
            ra=radii(a);rb=radii(b)
            print(modes[i],modes[j],[(t, round(dx.loc[t].max(),5), int(abs(ra.loc[20:t,'ever02']-rb.loc[20:t,'ever02']).max())) for t in [30,60,108,150,210] if t in ind])
        for th in ['ever005','ever02','ever05','d_min']:
            s=tab[th]
            for lo,hi in [(20,80),(60,120),(100,210)]:
                seg=s[(s.index>=lo)&(s.index<=hi)]
                if hi not in seg.index:continue
                print('local effective power',th,lo,hi,round(np.polyfit(np.log(seg.index),np.log(seg.values),1)[0],3))
            def score(X):
                train=(s.index>=35)&(s.index<=90); test=(s.index>100)&(s.index<=210)
                if test.sum()<10:return None
                beta=np.linalg.lstsq(X[train],s.values[train],rcond=None)[0]
                rmse=np.mean((s.values[test]-X[test]@beta)**2)**.5
                return round(rmse,2)
            t=np.asarray(s.index)
            print('test RMSE (fit c*f(t)+b on [35,90], test on all t>100)',th,{k:score(np.array([np.ones_like(t),f]).T) for k,f in [('t',t),('sqrt(t)',np.sqrt(t)),('sqrt(t log(t))',np.sqrt(t*np.log(np.maximum(t,1)))),('t^(2/3)',t**(2/3))]})
    fixed_report()
