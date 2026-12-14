"""Fixed linear entropy witness; quadrature diagnostics, not certificates."""
from joint import *
at=np.arctanh
z0=-.18
b0=np.array([.88,-.34,.23])
c=.4
l=np.sqrt(1-c*c)
a=c*at(l)/l
g=at(np.linalg.norm(b0))*b0/np.linalg.norm(b0)
g[2]-=at(b0[2])
k=C(b0)-g@b0-h(z0)-at(z0)*z0+h(l)-a*c
coef=a/np.sqrt(33/20)
cost=abs(k)+np.linalg.norm(g)+abs(at(z0)-2*coef)+8*coef
print('g, z, response factor, intercept, abs bound',g,at(z0),coef,k,cost)
assert cost<11
def linear(ks):
    return k+g@mean(B,ks)+at(z0)*mean(A,ks)[2]+coef*(v@responses(ks)[:,2])
for band,lo,hi in [('middle',1.45,1.70),('inner',1.2,1.60),('outer',1.6,1.85)]:
    tab={t:linear(keys(t,lo,hi)) for t in range(50,301,5)}
    print(band,'last nonpositive',max([t for t in tab if tab[t]<=0],default=None),'100,150,300',*[tab[t] for t in (100,150,300)])
def masses(times,d,K,n):
    x,w=np.polynomial.legendre.leggauss(n)
    tc=(1.05*d/1.57)**2
    h=K/(8*d*d)
    return 2.5*h/(151*np.pi/315)*(np.sinc((np.array(times)[:,None]+2.5*x-tc)*h/np.pi)**8@w)
with (D/'windows.csv').open('w',newline='') as f:
    out=csv.writer(f);out.writerow('kappa d last first_t last_t mass score_missing_penalized'.split())
    for K0 in (80,160,240,480):
        good=[]
        for d in range(12,27):
            last=d+d//10
            tabs={t:linear([(t,j) for j in range(d,last+1)]) for t in range(5,301,5)
                  if all((t,j) in g0 for j in range(d,last+1) for g0 in (A,B,P,*W[:3]))}
            weights=masses(list(tabs),d,K0,32)
            assert max(abs(weights-masses(list(tabs),d,K0,64)))<2e-13
            prob=sum(weights);assert 0<prob<=1+1e-12
            score=weights@list(tabs.values())-11*max(0,1-prob)
            out.writerow([K0,d,last,min(tabs),max(tabs),prob,score])
            if score>0:good.append(d)
        print('positive sampled scores',K0,good)
