"""Certify a three-sample two-copy coherence contrast on original infinite XXX half-line."""
import argparse,csv,sys
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'kernels'))
import sharp_kernel as k

def coherent(state,items,p,sites,delta):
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
        occ=wr=wi=0
        b=k.bit(j)
        for n,x in enumerate(labels):
            if x&b:
                empty=x^b
                i=index[empty];wt=weight[empty.bit_count()]
                occ+=mass[n]
                wr+=wt*(re[i]*re[n]+im[i]*im[n])
                wi+=wt*(re[i]*im[n]-im[i]*re[n])
        q=F(occ,den);z=p*(1-q)+(1-p)*q+w*F(wr,den)
        bloch=(1-2*q)**2+4*w*F(wr*wr+wi*wi,den*den)
        u=(bloch-(1-2*z)**2)/4
        assert 0<=u<=F(1,4)
        # Bloch transverse length/2 is 1-Lipschitz in trace distance;
        # squaring remains 1-Lipschitz on [0,1/2].
        ans[j]=max(0,u-delta),min(F(1,4),u+delta)
    return ans

if __name__=='__main__':
    pa=argparse.ArgumentParser()
    pa.add_argument('--cutoff',type=int,default=46);pa.add_argument('--distance',type=int,default=4)
    pa.add_argument('--times',nargs='*',default=['37/4','19/2','39/4'])
    pa.add_argument('--scaled-window',action='store_true',help='Generate all 37 quarter-time samples for d=6, cutoff 74.')
    
    args=pa.parse_args()
    if args.scaled_window:
        args.cutoff=74;d=6;ts=[F(k,4) for k in range(72,109)]
        name='scaled_window_samples_d6.csv'
    else:
        ts=list(map(F,args.times));d=args.distance
        name=f'certified_contrast_d{d}.csv'
    items=k.configurations(args.cutoff+1,True)
    k.asymmetry=coherent
    A,B=[k.certify(p,items,args.cutoff,{t:(d,) for t in ts},True) for p in (F(1,2),F(1,4))]
    out=[]
    for t in ts:
        a,ea,_=A[t];b,eb,_=B[t]
        out.append((b[d][0]-a[d][1],b[d][1]-a[d][0]))
    with (here/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','theta','cutoff','B_minus_A_u_lower','B_minus_A_u_upper'))
        for t,(lo,hi) in zip(ts,out):
            w.writerow((d,t,args.cutoff,k.decimal_outward(lo,False,10),k.decimal_outward(hi,True,10)))
        lo=sum(a for a,_ in out)/len(ts)
        hi=sum(b for _,b in out)/len(ts)
        w.writerow((d,'equal_weight_mean',args.cutoff,k.decimal_outward(lo,False,10),k.decimal_outward(hi,True,10)))
    print('rigorous window',d,float(lo),float(hi))
