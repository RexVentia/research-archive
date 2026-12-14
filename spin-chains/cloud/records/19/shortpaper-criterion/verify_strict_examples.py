"""Exact signs in the true half-line for two strictly ordered, uniform tilt pairs.
Uses the project's integer propagation and outward entropy primitives.
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import csv
base=Path(__file__).resolve().parent
import xxx_certificate as cert
N=16; degree=128; t=F(2)

def gap_interval(bounds1,bounds2,error=F(0)):
    return (bounds1[0]-bounds2[1]-error,bounds1[1]-bounds2[0]+error)

def main():
    waves=cert.taylor_vectors(N,degree,[t])[t]
    # Duhamel truncating at N sites: omitted vacuum-at-d norm ≤ tail.
    # Taylor remainder for a bounded self-adjoint 0≤K_N≤N is at most this term.
    unnormalized_error=t**(N+1)/factorial(N+1)/(1-t/(N+2))+(N*t)**(degree+1)/factorial(degree+1)
    assert unnormalized_error <F(42,10**11)
    # Local state T distance ≤ aggregate pure-state error to the unnormalised approximant's span.
    # Pins down entropy error via binary Fannes on the qubit before/after dephasing.
    gap_err=4*cert.increasing_entropy(unnormalized_error,unnormalized_error)[1]
    # Independent option: |∇_sphere C|≤2; distance≤2asin(E)≤(5/2)E for E≤1/2;
    # count both preparations => total gap error ≤ 10 E.
    gap_err=min(gap_err,10*unnormalized_error)
    cases=[(F(1,4),F(7500001,10000000),d) for d in (6,7,8,9,10)]+[(F(1,2),F(4999,10000),d) for d in (4,5,6,7)]
    with (base/'strict-examples.csv').open('w',newline='') as op:
        w=csv.writer(op);w.writerow(('p','q','d','t','initial_gap_lo','initial_gap_hi','exact_halfline_gap_lo','exact_halfline_gap_hi'))
        for p,q,d in cases:
            initial=gap_interval(cert.increasing_entropy(min(p,1-p),min(p,1-p)),cert.increasing_entropy(min(q,1-q),min(q,1-q)))
            assert initial[0]>0
            final=gap_interval(cert.asymmetry_interval(*waves,p,d,N),cert.asymmetry_interval(*waves,q,d,N),gap_err)
            w.writerow([str(p),str(q),d,str(t)]+[cert.decimal_outward(x,bool(i%2),13) for i,x in enumerate(initial+final)])
            print(p,q,d,float(final[0]),float(final[1]),flush=True)
if __name__=='__main__': main()
