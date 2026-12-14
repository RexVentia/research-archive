"""Exact rational outward bounds for the final implications. Standard library only."""
from fractions import Fraction as Q
from pathlib import Path
import json

def atan(x):
    terms=[(-1)**k*x**(2*k+1)/(2*k+1) for k in range(21)]
    return sum(terms[:-1]),sum(terms)

def log1p(x):
    assert x>=0
    z=x/(2+x)
    s=sum(2*z**(2*k+1)/(2*k+1) for k in range(20))
    return s,s+2*z**41/(41*(1-z*z))

def entropy_lo(v):
    # log(1/p) via scaling into [1,2)
    def loglo(x):
        n=0
        while x>=2:
            x/=2
            n+=1
        return n*log1p(Q(1))[0]+log1p(x-1)[0]
    return sum(p*loglo(1/p) for p in ((1+v)/2,(1-v)/2))

al,ah=atan(Q(1,5))
bl,bh=atan(Q(1,239))
pl,ph=16*al-4*bh,16*ah-4*bl
a,b,K=Q('1.85'),Q('2.05'),64
w=b-a
lam=log1p(Q(K,2)/(1+4*K/pl)**2)[0]
C=3*b/(2*pl*K*lam)
energy=2*C/a
deficit=w/(4*ph*C)
xx=1-deficit
cut=Q('.998')**2
space_time=1-xx/cut
density=w*space_time/(b*log1p(b/a-1)[1])
gap=entropy_lo(Q('.117'))+entropy_lo(Q('.998'))-log1p(Q(1))[1]-Q('.00052')
assert energy<Q('3.524')<Q('5.53228') and C<Q('3.260')
assert xx<Q('.995118')<cut==Q('.996004')
assert gap>Q('.0005') and 1-Q('.9953')/cut>Q('.0007')
assert density>Q('.00084') and space_time>Q('.00089')
out={}
for key,x in dict(C_upper=C,energy_upper=energy,xx_upper=xx,
                  gap_lower=gap,space_time_lower=space_time,density_lower=density).items():
    unit=10**12
    v=-((-x*unit)//1) if key.endswith('upper') else (x*unit)//1
    out[key]=f'{v//unit}.{v%unit:012d}'
print(out)
Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
