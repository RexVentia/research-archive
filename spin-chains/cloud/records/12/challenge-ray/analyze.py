"""Summarize finite-time evidence without imposing a scaling law."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import entr
here=Path(__file__).resolve().parent
def frame(path):
    x=pd.read_csv(path); a,b=[x[x.p==v].set_index(['t','d']) for v in (.5,.25)]
    h=lambda q:entr(q)+entr(1-q)
    J=a.diagonal_entropy-b.diagonal_entropy
    G=a.asymmetry-b.asymmetry
    return pd.DataFrame({'gap':G,'occupation_term':J,'mixing_term':a.entropy-b.entropy,'angle_term':h((1-(1-2*a.occupation)/a.bloch_length)/2)-h((1-(1-2*b.occupation)/b.bloch_length)/2),'lam_A':a.small_eigenvalue,'lam_B':b.small_eigenvalue,'q_A':a.occupation,'q_B':b.occupation})
def main():
    coarse,middle,fine,best=[frame(next(here.glob(f'sites_N{n}_*.csv'))) for n in (62,70,82,90)]
    assert len(best)==257*19
    steps=[];widths=[]
    for v in (1.,1.5,2.,2.25,2.5,3.):
        for d in range(3,19):
            t=round(4*(d/v)**2)/4
            if (t,d) not in best.index:continue
            r=best.loc[t,d]
            ref=(middle.loc[t,d] if (t,d) in middle.index else pd.Series(dtype=float))
            weak=(coarse.loc[t,d] if (t,d) in coarse.index else pd.Series(dtype=float))
            steps.append(dict(ray_coefficient=v,site=d,sample_time=t,**r,fine_minus_best=fine.loc[t,d].gap-r.gap,medium_minus_best=ref.get('gap',np.nan)-r.gap,coarse_minus_best=weak.get('gap',np.nan)-r.gap))
            if v!=2 or r.gap>=0:continue
            series=best.xs(d,level='d').gap
            lo=hi=t
            while lo-.25 in series.index and series[lo-.25]<0:lo-=.25
            while hi+.25 in series.index and series[hi+.25]<0:hi+=.25
            widths.append((d,t,lo,hi,hi-lo,hi==64,len(series.loc[lo:hi])))
    f=pd.DataFrame(steps)
    f.to_csv(here/'ray_summary.csv',index=False,float_format='%.12g')
    pd.DataFrame(widths,columns='d center first_negative_grid last_negative_grid grid_span right_censored negative_samples'.split()).to_csv(here/'sampled_widths.csv',index=False)
    print(f[f.ray_coefficient==2][['site','sample_time','gap','occupation_term','mixing_term','angle_term','lam_A','lam_B','fine_minus_best','medium_minus_best','coarse_minus_best']].round(5).to_string(index=False))
    print('widths',widths)
if __name__=='__main__':main()
