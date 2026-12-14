"""Cover d=27 using both true endpoints and the archived lower bound on G''."""
import csv
from fractions import Fraction as F
from retime import HERE,proof,decimal,up
from windows import lower_curvature
def build():
    ts=[F(130)+F(j,24) for j in range(121)]
    gs=[F(proof(t,27,F(0),192)[4]) for t in ts]
    joins=[]
    with (HERE/'d27_cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['left','right','G_upper'])
        for t,u,gt,gu in zip(ts,ts[1:],gs,gs[1:]):
            h=u-t;K=lower_curvature(t,u,27,True)
            assert K is not None and K>0
            vertex=F(1,2)+(gu-gt)/(K*h*h)
            for j in range(12):
                a,b=F(j,12),F(j+1,12)
                x=max(a,min(b,vertex));value=up((1-x)*gt+x*gu+K*h*h*x*(1-x)/2)
                l,r=t+a*h,t+b*h;w.writerow([str(l),str(r),decimal(value)])
                if value<0:
                    if joins and joins[-1][1]==l:
                        joins[-1][1]=r;joins[-1][2]=max(joins[-1][2],value)
                    else:joins.append([l,r,value])
    print([(str(a),str(b),decimal(c)) for a,b,c in joins])
if __name__=='__main__':build()
