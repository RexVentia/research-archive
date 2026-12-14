"""Re-evaluate true half-line witness using the manuscript's certified residual kernel."""
import csv
import sys
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'challenge-bridge/kernels'))
import sharp_kernel as k

def bell_moments(state,items,p,sites,delta):
    labels=[mask for mask,_ in items]
    index={mask:j for j,mask in enumerate(labels)}
    w=4*p*(1-p)
    top=max(x.bit_count() for x in labels)
    weight=[w.numerator**n*w.denominator**(top-n) for n in range(top+1)]
    re,im=map(lambda u:u.tolist(),state)
    mass=[weight[x.bit_count()]*(r*r+i*i) for x,r,i in zip(labels,re,im)]
    den=sum(mass)
    ans={}
    for j in sites:
        b=k.bit(j)
        occ=wr=wi=0
        for n,x in enumerate(labels):
            if x&b:
                empty=x^b
                i=index[empty];wt=weight[empty.bit_count()]
                occ+=mass[n]
                wr+=wt*(re[i]*re[n]+im[i]*im[n])
                wi+=wt*(re[i]*im[n]-im[i]*re[n])
        q=F(occ,den);z=p*(1-q)+(1-p)*q+w*F(wr,den)
        r2=(1-2*q)**2+4*w*F(wr*wr+wi*wi,den*den)
        u=(r2-(1-2*z)**2)/4
        det=(1-r2)/4
        assert 0<=u<=F(1,4) and 0<=det<=F(1,4)
        ans[j]=(det,u,delta)
    return ans

def run():
    ts={F(5):(3,),F(7):(2,),F(33,4):(3,)}
    cut=41
    items=k.configurations(cut+1,True)
    k.asymmetry=bell_moments
    A,B=[k.certify(p,items,cut,ts,True) for p in (F(1,2),F(1,4))]
    with (here/'certified_bell.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','theta','new_W_lower','new_W_upper','old_uB_minus_uA_lower','old_uB_minus_uA_upper'])
        for t,(d,) in ts.items():
            a,_,_=A[t];b,_,_=B[t]
            da,ua,ea=a[d];db,ub,eb=b[d]
            center=da+ub-F(1,4)
            old=ub-ua
            gap=ea+eb
            row=[d,t,k.decimal_outward(center-gap,False,10),k.decimal_outward(center+gap,True,10),k.decimal_outward(old-gap,False,10),k.decimal_outward(old+gap,True,10)]
            w.writerow(row);print(row)
if __name__=='__main__':run()
