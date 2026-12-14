"""Whole-line lower bound for the positive sinc^4 window, using rational arithmetic."""
import csv,sys
from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path
from functools import cache
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第二轮/频率/严格核验'))
from gamma_bound import M,sqrt_up,decimal
GRID=10**20
PI=F('3.141592653589793238462643383279502884197')
def atan(x):
    s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(32))
    return s,s+x**65/65
l,h=atan(F(1,5))
p,q=atan(F(1,239))
assert PI<16*l-4*q<16*h-4*p<PI+F(1,10**39)
assert F(16,5)**36/factorial(36)<F(1,GRID)
PI_HI=PI+F(1,10**39)

@cache
def sinc4(x):
    if not x:return F(1)
    x=abs(x)
    n=round(x/(2*PI))
    assert n<=10000
    k=((x-2*n*PI)*GRID).__floor__()
    assert abs(k)<=F(16,5)*GRID
    # Degree 35 at k/GRID, with exact integer numerators.
    term=k*GRID**34
    s=0
    for j in range(1,36,2):
        s+=(-1)**(j//2)*(factorial(35)//factorial(j))*term
        if j<35:term=term//(GRID*GRID)*k*k
    lower=max(F(0),F(abs(s),GRID**35*factorial(35))-F(3,GRID))
    return F(((lower/x)**4*10**18).__floor__(),10**18)

def data():
    z={}
    for path in (HERE.parent/'严格比较/archive.csv',HERE/'extra.csv'):
        with path.open() as f:
            for r in csv.DictReader(f):
                d=int(r['d']);j=2*F(r['t'])
                assert j.denominator==1
                if j>308:continue
                v=F(r['W_lower'])
                assert -1<=v<=1
                z[d,int(j)]=max(z.get((d,int(j)),F(0)),v+1)
    assert len(z)==25*301+4*61
    return z

def samples(z,R):
    return [F(3,4)]+[sum(z.get((d,j),0) for d in range(R,2*R))/R for j in range(1,309)]

def bound(z,R,center,b):
    vals=samples(z,R)
    # Real Hamiltonian and initial state make W even in time.
    total=sum(v*(sinc4(b*(F(j,2)-center)/R**2)+
                 (sinc4(b*(-F(j,2)-center)/R**2) if j else 0))
              for j,v in enumerate(vals) if v)
    trap=total*F(3*b,4*R*R)/PI_HI
    omega=F(2*b,R*R)
    u=[omega**j*sqrt_up(F(6,(2*j+1)*(2*j+2)*(2*j+3))) for j in range(9)]
    costs=[sum(comb(j,l)*u[l]*u[j-l] for l in range(j+1)) for j in range(9)]
    D=[F(2),*M[1:]]
    rem,m=min((sum(comb(i,j)*costs[j]*D[i-j] for j in range(i+1))/(2**i*den),i)
              for i,den in [(4,720),(6,30240),(8,1209600)])
    return [R,center,b,4*b,m,decimal(trap),decimal(rem,True),decimal(trap-rem-1)]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    z=data()
    with (HERE/'band.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('R center_t b scaled_width order trap_plus_one_lower remainder_upper lower'.split())
        for R in range(5,18):
            for center,b in [(F(3*R*R,5),22),(F(R*R,2)+5,32)]:
                row=bound(z,R,center,b)
                w.writerow(row)
                print(*row,flush=True)
