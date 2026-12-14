"""A negative-binomial time filter for a one-site, two-replica sign witness."""
from pathlib import Path
from argparse import ArgumentParser
import numpy as np
import pandas as pd
from scipy.stats import nbinom
from scipy.optimize import brentq
from scipy.special import xlogy, xlog1py

def h(p):
    return -xlogy(p,p)-xlog1py(1-p,-p)
pcrit=brentq(lambda x:h(x)-np.log(2)/2,1e-12,0.5)
THRESHOLD=0.25-2*pcrit*(1-pcrit)
if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='?',default=Path(__file__).resolve().parent)
    parser.add_argument('--write',type=Path)
    args=parser.parse_args()
    rows=[]
    for dim,step in [(24,8),(16,6)]:
        arr=[]
        for p in [25,50]:
            filename=args.folder/f'N260_D{dim}_step{step}_p{p}.csv'
            if not filename.exists():
                filename=filename.with_suffix('.csv.gz')
            df=pd.read_csv(filename,usecols=['theta','d','coherence_abs'])
            u=df.pivot(index='theta',columns='d',values='coherence_abs')**2
            assert len(u)==420 and list(u.index)==list(np.arange(1,421)/2)
            arr.append(np.vstack([np.full((1,u.shape[1]),p/100*(1-p/100)),u]))
        dif=arr[0]-arr[1]
        ns=np.arange(dif.shape[0])
        for k in (4,12,32):
            for d in range(2,26):
                mean=5*d*d/8
                q=k/(k+2*mean)
                weights=nbinom.pmf(ns,k,q)
                tail=nbinom.sf(ns[-1],k,q)
                assert abs(weights.sum()+tail-1) < 1e-13
                observed=float(weights@dif[:,d])
                rows.append([dim,step,d,k,mean,tail,observed,observed-tail/4,observed+tail/4,THRESHOLD])
    report=pd.DataFrame(rows,columns=['dimension','steps_per_unit','d','shape','mean_theta','tail_weight','partial_witness','pessimistic','optimistic','threshold'])
    if args.write:
        report.to_csv(args.write,index=False)
    for k in (4,12,32):
        x=report[(report['shape']==k)&(report.dimension==24)]
        good=x[x.pessimistic>THRESHOLD]
        print('shape',k,'pass',good.d.tolist())
        print(x[x.d.isin([6,8,12,16,17,18,19])][['d','pessimistic','tail_weight']].round(5).to_string(index=False))
    base=report[report['shape']==12].pivot(index='d',columns='dimension',values='pessimistic')
    print('sensitivity on 6--17:',(base[24]-base[16]).loc[6:17].abs().max(), 'delta*',THRESHOLD)
