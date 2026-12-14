"""Evaluate the exact binary spectra and the uniform root approximation."""
from pathlib import Path
import csv
import mpmath as mp

mp.mp.dps = 75
P = mp.mpf
pa,pb,u = map(P, ('0.1','0.5','0.09'))
out=Path(__file__).resolve().parent
def entropy(t,a):
    if t<=0: return P(0)
    if a==1: return -t*mp.log(t)-(1-t)*mp.log1p(-t)
    return mp.log1p(mp.expm1(a*mp.log1p(-t))+mp.power(t,a))/(1-a)
def H(a,e):
    return pa**a - (pa-u)**a-pb**a+(pb-u-e)**a
def k(p,v):
    return v-p*mp.log(p)+(p-v)*mp.log(p-v)
def scaled_gap(Y,a,e):
    x=mp.exp(-Y)
    def term(p,v):
        if p==pa and Y==0:
            lam=0
        else:
            d=x*(p-v-p*p*x)
            lam=2*d/(1+mp.sqrt(1-4*d))
        return entropy(p*x,a)-entropy(lam,a)
    return (term(pa,u)-term(pb,u+e))/x
def ypred(a,e):
    if a==1: return (k(pa,u)-k(pb,u+e))/e
    return mp.log(-H(a,e)/(a*e))/(a-1)
def bisect(f,lo,hi):
    flo,fhi=f(lo),f(hi)
    if flo*fhi>=0: raise ArithmeticError((lo,hi,flo,fhi))
    for _ in range(180):
        mid=(lo+hi)/2
        v=f(mid)
        if mp.sign(v)==mp.sign(flo): lo=mid
        else: hi=mid
    return (lo+hi)/2
def write(name,header,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header)
        for row in rows: w.writerow([mp.nstr(v,23) if isinstance(v,mp.mpf) else v for v in row])
def main():
    K=k(pa,u)-k(pb,u)
    print('K0',mp.nstr(K,13),'sc',mp.nstr(-1/K,12))
    rows=[]
    for e in map(P,('0.0325','0.01','0.001','0.0001')):
        low=bisect(lambda a:H(a,e),P('.1'),P(1))
        high=bisect(lambda a:entropy(pa,a)+entropy(P('.5')-mp.sqrt(u+e),a)-mp.log(2),P(1),P(2))
        rows.append((e,low,high,(low-1)/e))
        print('bounds',*[mp.nstr(z,12) for z in rows[-1]])
    write('indices.csv',['epsilon','critical_small_x_index','initial_equality_index','scaled_lower_index'],rows)
    rows=[]
    for e in map(P,('0.01','0.001','0.0001')):
        for s in map(P,('-4','-2','0','2','5')):
            a=1+s*e
            y0=ypred(a,e)
            y=bisect(lambda v:scaled_gap(v,a,e),P(0),2*y0)
            z=mp.log1p(s*K)/s if s else K
            rows.append((e,s,a,y,mp.exp(-y),e*y,z,y0,y-y0))
            if s==2: print('scale',*[mp.nstr(v,10) for v in rows[-1]])
    write('double_scaling.csv',['epsilon','s','alpha','Y_exact','x_exact','eps_Y_exact','limiting_eps_Y','Y_asymptotic','Y_exact_minus_asymptotic'],rows)
    rows=[]
    for e in map(P,('0.0325','0.01','0.001','0.0001')):
        for a in map(P,('0.9','0.95','1','1.05','1.10','1.2')):
            if not (H(a,e)<0 and scaled_gap(0,a,e)>0):continue
            y0=ypred(a,e)
            y=bisect(lambda v:scaled_gap(v,a,e),P(0),max(2*y0,P(50)))
            rows.append((e,a,mp.exp(-y),y,y0))
    write('fixed_index.csv',['epsilon','alpha','x_exact','Y_exact','Y_asymptotic'],rows)
if __name__=='__main__':
    main()
