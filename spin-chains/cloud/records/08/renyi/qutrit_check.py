"""Independent direct diagonalization of a genuine three-level decay model."""
from pathlib import Path
import csv
import mpmath as mp

mp.mp.dps=75
m=mp.mpf
P_A,P_B,V,C,U=map(m,('.1','.4','.01','.05','.08'))

def tr_plog(p,u):
    weights=mp.eigsy(mp.matrix([[p-u,V],[V,C]]),eigvals_only=True)
    return sum(v*mp.log(v) for v in weights)

def k(p,u):
    return u-tr_plog(p,0)+tr_plog(p,u)

def direct(x,p,u,a):
    rho=mp.matrix([[1-x*(p+C),mp.sqrt(x*u),0],[mp.sqrt(x*u),x*p,x*V],[0,x*V,x*C]])
    pinched=rho.copy()
    pinched[0,1]=pinched[1,0]=0
    Z,L=[mp.eigsy(A,eigvals_only=True) for A in (pinched,rho)]
    if a==1:return sum(-z*mp.log(z) for z in Z)+sum(z*mp.log(z) for z in L)
    return mp.log(sum(z**a for z in Z)/sum(z**a for z in L))/(1-a)

def main():
    print('K0',mp.nstr(k(P_A,U)-k(P_B,U),15))
    e=m('.01')
    rows=[]
    for a in map(m,('.99','1','1.02')):
        def g(Y):
            x=mp.exp(-Y)
            return direct(x,P_A,U,a)-direct(x,P_B,U+e,a)
        lo,hi=m(0),m(40)
        assert g(lo)>0 and g(hi)<0
        for _ in range(100):
            mid=(lo+hi)/2
            if g(mid)>0:lo=mid
            else:hi=mid
        y=(lo+hi)/2
        rows.append((a,e,mp.exp(-y),y))
        print('root',*[mp.nstr(z,12) for z in rows[-1]])
    with Path(__file__).with_name('qutrit_check.csv').open('w',newline='') as file:
        writer=csv.writer(file);writer.writerow(('alpha','epsilon','xstar_numerical','log_inverse_retention'));writer.writerows([[mp.nstr(v,25) for v in r] for r in rows])
if __name__=='__main__':main()
