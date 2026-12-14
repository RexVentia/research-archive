"""A fixed supporting line using only the second moment. Exact rational log checks."""
from fractions import Fraction as Q
from pathlib import Path
import csv,math
D=Path(__file__).resolve().parent
a=Q(2,3)
def candidate(n,b):
    v=[1.]
    for j in range(n+1):
        x=j/n;y=b-float(a)*(1-2*x)**2+x*math.log(v[-1])
        if y<=0:return None
        if j<n:v.append(-math.expm1(-y/(1-x)))
    return v[1:]
def neglog(x):
    # Reduce to [1/2,1]. Atanh power series with positive geometric tail.
    def hi(y):
        t=(1-y)/(1+y)
        return 2*(sum(t**(2*j+1)/(2*j+1) for j in range(12))+t**25/(25*(1-t*t)))
    k=0
    while x<Q(1,2):k+=1;x*=2
    return k*hi(Q(1,2))+hi(x)
def fit(n):
    lo,hi=0.,3.
    for _ in range(50):
        b=(lo+hi)/2
        if candidate(n,b):hi=b
        else:lo=b
    # A minimax solution can be unstable in forward recursion. Symmetrize.
    q=candidate(n,hi+1e-10)
    r=[Q(round((q[j]+1-q[-1-j])*5e8),10**9) for j in range(n)]
    assert all(0<x<1 for x in r)
    def cost(j):
        x=Q(j,n)
        return a*(1-2*x)**2+((1-x)*neglog(1-r[j]) if j<n else 0)+(x*neglog(r[j-1]) if j else 0)
    b=Q(math.ceil(max(cost(j) for j in range(n+1))*10**6),10**6)
    assert all(cost(j)<=b for j in range(n+1))
    print(n,float(b),round(hi,8))
    return b,r
lines={n:fit(n) for n in (5,9,17)}
with (D/'predictors.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['length','slope','intercept','other_negatives','predict_negative'])
    for n,(b,r) in lines.items():
        for j,x in enumerate(r):w.writerow([n,a,b,j,x])
with (D/'whole.csv').open() as f, (D/'linear.csv').open('w',newline='') as out:
    w=csv.writer(out);w.writerow(['t','center','length','margin'])
    count={n:0 for n in lines}
    for z in csv.DictReader(f):
        n=int(z['length'])
        score=float(z['CBmean'])+float(a)*float(z['M2'])-float(lines[n][0])
        assert score<float(z['conditional'])+1e-8
        count[n]+=int(score>0)
        if (int(z['t']),int(z['center']))==(325,28):print(n,score)
        w.writerow([z['t'],z['center'],n,score])
    print(count)
