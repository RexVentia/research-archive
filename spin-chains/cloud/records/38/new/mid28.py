"""Positive order from half-unit records with local-time moment interpolation."""
from cert28 import F,choose,out,decimal,down,up
from windows import vol
import sys
from order_cert import BASE
sys.path.insert(0,str(BASE/'input/prior/next-certs/next-time'))
from first_wait import node,entropy,Fdet
from gram import make
from functools import cache
import csv
from cell_envelope28 import cell_rect,rect_delta
bins=12
slots=list(range(-3,5))
@cache
def kernel(p,c,j):
    w,e=make(p,8,F(j,bins),c)
    return w,e
def interp(rows,p,t,j):
    if j in (0,bins):return rows[t+F(j,2*bins)]
    rect=[]
    for c in (1,2):
        weights,e=kernel(p,c,j)
        # All arithmetic after the Gram solver selects its rational weights is outward.
        x=[rows[t+F(k,2)][c-1] for k in slots]
        lo=sum(w*r[0 if w>=0 else 1] for w,r in zip(weights,x))-e
        hi=sum(w*r[1 if w>=0 else 0] for w,r in zip(weights,x))+e
        top=F(1) if c==1 else F(1,4)
        rect.append((max(F(0),lo), min(top,hi)))
    return rect
def main():
    rows={}
    for p in (2,1):
        ns={}
        for i in range(101,221):
            t=F(i,2)
            e,_,row,_=choose(p,t,28);v=vol(114,28,t.__ceil__(),p)
            yl,dl=node(row,28,e)
            ns[t]=[(max(F(0),yl[0]-v),min(F(1),yl[1]+v)),(max(F(0),dl[0]-v),min(F(1,4),dl[1]+v))]
        rows[p]=ns
    with (out/'mid28.csv').open('w',newline='') as file:
        w=csv.writer(file);w.writerow(['left','right','G_lower']);least=F(1)
        for i in range(104,214):
            t=F(i,2)
            for sub in range(bins):
                left=t+F(sub,2*bins);right=left+F(1,2*bins)
                def deltar(p):
                    endpoints=[interp(rows[p],p,t,j) for j in (sub,sub+1)]
                    return rect_delta(cell_rect(p,*endpoints,right-left))
                a,b=deltar(2),deltar(1)
                g=down(a[0]-b[1])
                if g<=0:
                    print('positive until',left,'first failed',g,'minimum',decimal(least),flush=True);return
                w.writerow([str(left),str(right),decimal(g)]);least=min(least,g)
            file.flush()
            if t.denominator==1 and t.numerator%5==0:print(t,decimal(least),flush=True)
        print('positive until',right,'minimum',decimal(least),flush=True)
if __name__=='__main__':main()
