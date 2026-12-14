"""Extend fixed-tilt positive-order prefix with independent interpolation and sharper product-formula residual."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'next-geo'))
sys.path.insert(0,str(root/'work24'))
import analyze as _original_paths
import run_signed as signed
from functools import cache
from fractions import Fraction as F
import csv
from split_sharp import sharp
from continue_witness import errors
from first_interp import gap
from gram_cert import nodes
from decide import ceilD,entropy
import finer as base
def computed(nm,d):
    p=2 if nm=='Anew' else 1
    n,s,data=base.load(nm)
    out={}
    pad=lambda t: F(0)
    for t,row in data.items():
        if not 75<=t<=88:continue
        rad=F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+sharp(n,s,t,F(p,4))
        a=base.fw.node(row,d,rad)
        vol=pad(t)
        # evaluate additional independently certified continuation N=114.
        r,parts=errors(p,t,local=True)
        e=parts[0]+parts[1]+sharp(114,60,t-50,F(p,4))
        b=base.fw.node(r,d,e)
        # Original Gram procedure applies to all true halfline moments. det and y are
        # 1-Lipschitz; both finite-volume comparisons must be included before intersecting.
        from echo import product_bound
        va=product_bound(n,d,int(t.__ceil__()),F(p,4));vb=product_bound(114,d,int(t.__ceil__()),F(p,4))
        out[t]=tuple((max(F(0),a[k][0]-va,b[k][0]-vb),min(F(1) if k==0 else F(1,4),a[k][1]+va,b[k][1]+vb)) for k in range(2))
    return out
cached=cache(computed)
import gram_cert,merge_more,hermitian
for mod in (base,signed,gram_cert,merge_more,hermitian):
    mod.db=cached
if __name__=='__main__':
    d=int(sys.argv[1]);start=F(sys.argv[2]);end=F(sys.argv[3]);bins=int(sys.argv[4]);t=start
    folder=Path(__file__).resolve().parent
    with (folder/f'after84_{d}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','from','to','G_lower'])
        while t<end:
            nod=F(int(2*t),2);j=int((t-nod)*2*bins);lo=signed.bothgap(d,nod,j,bins)
            if lo<=0:break
            t2=t+F(1,2*bins);w.writerow([d,t,t2,base.c.outlo(lo)]);t=t2
            f.flush()
    print(d,'end',t,'G_lo next cell',float(lo))
