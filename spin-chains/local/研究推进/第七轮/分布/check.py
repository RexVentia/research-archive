"""Exact finite-length contribution and trajectory inventory."""
from common import *
from fractions import Fraction as F
def bound(n,d,t):
    z=F(2);mu=F(3,4);lam=F(5,2)
    e=sum(mu**j/math.factorial(j) for j in range(24))+2*mu**24/math.factorial(24)
    x=((1/mu+1/(lam-mu))*z**(1-n)*e**t)**10/lam**(3*(n-1-d))
    k=0
    while x<F(1,10**(10*(k+1))):k+=1
    return k
out=[]
for tag,n,t,kind in [('N641_D16_s2',641,750,'p'),('N451_D24_s3',451,400,'p'),('N641_D16_s2',641,750,'k'),('N331_D20_s3',331,250,'k')]:
    for p in ([1,2] if kind=='p' else [3,5,7]):
        path=(D if kind=='p' else D.parent/'弱场判据')/f'{tag}_{kind}{p}.csv'
        tab=list(read(path));seen={(int(r['t']),int(r['d'])) for r in tab}
        assert len(tab)==len(seen)
        expected={(i,j) for i in range(5 if kind=='p' else 0,t+1,5) for j in range(math.ceil(2.8*math.sqrt(i))+12 if kind=='p' else 85)}
        assert seen==expected
        assert max(abs(float(r['mass'])+float(r['loss'])-1) for r in tab)<2e-8
        d=96;e0=p/4 if kind=='p' else .5/p
        row=tab[-1];out.append([path.name,t,d,bound(n,d,t),float(row['loss']),e0,float(row['energy'])])
        print(out[-1])
save(D/'checks.csv','file end prefix_last exponent loss initial_energy final_energy',out)
