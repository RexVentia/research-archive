"""Certified connected-order tail for the symmetric projection sweep, with a boundary-only cubic generator."""
from fractions import Fraction as F
from functools import cache
from math import factorial
import sys
from pathlib import Path
from collections import defaultdict
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'next-certs'/'next-distance'))
from charge import charge_constant
from energy import energy_strang
# A length-k support path may visit only indices at distance at most k from its anchor.
@cache
def sequence(prefix,anchor,H):
    state={(0,anchor,anchor):F(1)}
    for i in reversed(prefix):
        if abs(i-anchor)>H:continue
        nxt=defaultdict(F,state)
        for (k,l,r),val in state.items():
            if i<l-1 or i>r+1 or (k==0 and i==anchor):continue
            # Once a commutator has occurred, all further nested adjoints have norm <= 1.
            # The first commutator of two self-adjoint projections has norm <= 1/2.
            mul=F(1) if k else F(1,2)
            for q in range(1,H-k+1):
                nxt[k+q,min(l,i),max(r,i)]+=mul*val/F(2**q*factorial(q))
        state=nxt
    return tuple(sum(v for (k,l,r),v in state.items() if k==q) for q in range(H+1))
@cache
def bulk(H):
    n=2*H+3;j=H+1;word=tuple(range(n))+tuple(reversed(range(n)))
    a=word.index(j);b=word.index(j,a+1)
    return [(u+v)/2 for u,v in zip(sequence(word[:a],j,H),sequence(word[:b],j,H))]

def sharp(n,s,T,p):
    # |F_remainder| <= N [sum_{k=4}^H b_k u^k + B_R (u/R)^(H+1)/(1-u/R)].
    # R=1/4; exp(1/4)<9/7, hence B_R <= (9/7)/(2-9/7)^2 < 2.53.
    H=7;u=F(1,s);R=F(1,4);b=bulk(H);BR=F(253,100)
    rem=n*(sum(b[k]*u**k/(k+1) for k in range(4,H+1))+BR*(u/R)**(H+1)/(H+2)/(1-u/R))
    # F_2 norm <= M/8 on the exact input. F_3=[-iK,F_2]/3.
    # C=Q+D, D supported on the first three spins, norm<=1.5. Four local projectors suffice.
    # ||[K,D]|| <= 4||D|| since ||ad_P||<=1. Thus ||F_3|| <=6/24.
    return T*(charge_constant(p)*u**2/24+F(1,4)*u**3/4+rem)
if __name__=='__main__':
    print('coefs',*[float(x) for x in bulk(7)])
    for n,s,t in [(72,144,40),(72,192,10),(114,60,50),(114,50,20),(114,42,10),(114,40,5)]:
        p=F(1,2);a=energy_strang(n,s,t,p,charge_constant(p));b=sharp(n,s,F(t),p);print(n,s,t,float(a),float(b),float(a-b))
