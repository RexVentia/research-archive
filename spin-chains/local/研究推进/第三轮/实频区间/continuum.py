"""Prove monotonicity on a real interval and a uniform limitation of the node-bound method."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import csv,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'严格比较'))
from integrate import read,region,H,decimal
from gamma_bound import integrate
G=10**30
def up(x):
    return (x*G).__ceil__()

def barrier(values):
    n=len(values)-1
    assert all(-1<=v<=1 for v in values) and all(v<=F(-1,10) for v in values[1:6])
    w=[up((1+v)/(2 if j==n else 1)) for j,v in enumerate(values)]
    small=F(n*(n+1),10**6)
    r=F(1,7)
    large=F(9,10)+8*r**6*(6-5*r)/(1-r)**2
    z=F(1,1000)
    high=F(0)
    while True:
        # exp(-z) <= reciprocal of a positive partial sum
        q=up(1/sum(z**j/factorial(j) for j in range(27)))
        power=G
        total=0
        for j in range(1,n+1):
            power=(power*q+G-1)//G
            total+=j*w[j]*power
        high=max(high,z*z*total/G**2)
        if z>=2:break
        z*=F(11,10)
    mid=high*F(400,399)
    return small,mid,large,max(small,mid,large)

def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    z=read(HERE.parent/'严格比较/nodes.csv')
    with (HERE/'slope.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['R','x','order','J_lower'])
        for R in range(5,10):
            data=region(z,R)
            assert data[0]==-F(1,4) and H==F(1,2)
            minimum=F(1)
            for j in range(245,261):
                x=F(j,100)
                order,*_,lo=integrate(data,x/R**2,2)
                w.writerow([R,x,order,decimal(lo)])
                minimum=min(minimum,lo)
            bound=minimum-F(16,8*245**2)
            print('monotone',R,decimal(bound),flush=True)
            assert bound>0
    with (HERE/'barrier.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['R','small_upper','middle_upper','large_upper','all_upper'])
        for R in range(10,16):
            v=barrier(region(z,R))
            print('barrier',R,decimal(v[-1],True),flush=True)
            w.writerow([R,*[decimal(x,True) for x in v]])
            assert v[-1]<1

if __name__=='__main__':main()
