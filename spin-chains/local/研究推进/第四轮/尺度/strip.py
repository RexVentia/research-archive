"""Exact curvature and continuous strip verification, standard library."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'实频'))
from verify import nodes,decimal

def trace_bound(p,lam,c):
    # Similarity by diag(a_00,a_10,a_01,a_11), expressed as
    # congruence by its inverse. K commutes with this diagonal.
    h=F(1,2)
    K=[[0,0,0,0],[0,1+h,-h,0],[0,-h,h,0],[0,0,0,1]]
    v=list(map(sum,K))
    w=[sum(a*b for a,b in zip(row,v)) for row in K]
    prob=[(1-p)**2,p*(1-p),p*(1-p),p*p]
    M=[[2*v[i]*v[j]-w[i]-w[j]+lam+(c/prob[i] if i==j else 0)
        for j in range(4)] for i in range(4)]
    pivots=[]
    while M:
        q=M[0][0]
        assert q>0
        pivots.append(str(q))
        M=[[row[j]-row[0]*M[0][j]/q for j in range(1,len(M))] for row in M[1:]]
    print('p, positive pivots',p,pivots)
    return lam+2*c

def main():
    A=trace_bound(F(1,2),0,F(651,1000))
    B=trace_bound(F(1,4),1,F(126,1000))
    M=2*(A+F(3,4)+B**2/4)
    assert M<F('4.89')
    z=nodes(False)
    out=[]
    for i in range(51,278):
        # Entire closed cell and all sites ever in 6/5 <= (d+1/2)/sqrt(t) <= 8/5.
        ds=[d for d in range(32) if 72*i<=25*(2*d+1)**2<=128*(i+1)]
        assert len(ds)>=2 and set(ds)<=set(z) and 25*65**2>128*(i+1)
        lo=min(z[d][i] for d in ds);hi=min(z[d][i+1] for d in ds)
        def lower(d):
            a,b=z[d][i:i+2]
            u=min(1,max(0,F(1,2)+4*(a-b)/M))
            return (1-u)*a+u*b-M*u*(1-u)/8
        val=min(map(lower,ds))
        assert val>0
        out.append([str(F(i,2)),str(F(i+1,2)),min(ds),max(ds),str(lo),str(hi),decimal(val)])
    with (HERE/'strip.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('t0 t1 d_min d_max left_min right_min W_lower'.split());w.writerows(out)
    print('M',M,float(M),'cells',len(out),'site cells',sum(v[3]-v[2]+1 for v in out))
    print('worst',min(out,key=lambda v:F(v[-1])),'first last',out[0],out[-1])
if __name__=='__main__':main()
