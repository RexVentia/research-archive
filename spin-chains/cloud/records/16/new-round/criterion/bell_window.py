"""Trace-norm and moment certificate for the average Bell contrast at d=3."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'horizon-tilt'),str(root/'old-cert/challenge-bridge')]
from bell_check import bell_moments,k
from certify_time_window import derivative_bound
from mpmath import iv
out=Path(__file__).parent
def run():
    d=3;ts=[F(8),F(33,4),F(17,2)];cut=41
    items=k.configurations(cut+1,True)
    k.asymmetry=bell_moments
    A,B=[k.certify(p,items,cut,{t:(d,) for t in ts},True) for p in (F(1,2),F(1,4))]
    bounds=[]
    for t in ts:
        da,_,ea=A[t][0][d]
        _,ub,eb=B[t][0][d]
        W=da+ub-F(1,4)
        bounds.append((W-ea-eb,W+ea+eb))
    d4=sum(derivative_bound(p) for p in (F(1,2),F(1,4)))
    err=F(7,720)*F(1,4)**4*d4
    lo=(bounds[0][0]+10*bounds[1][0]+bounds[2][0])/12-err
    hi=(bounds[0][1]+10*bounds[1][1]+bounds[2][1])/12+err
    with (out/'bell_window.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['distance','theta_or_kernel','W_lower','W_upper'])
        for t,(a,b) in zip(ts,bounds):
            w.writerow([d,t,k.decimal_outward(a,False,10),k.decimal_outward(b,True,10)])
        w.writerow([d,'triangle',k.decimal_outward(lo,False,10),k.decimal_outward(hi,True,10)])
    print('window',float(lo),float(hi),'error',float(err))
    # The global tangent intercept is max_{z in [0,.5]} h(z)/(4ln2)-z(1-z).
    # Strict concavity in z(1-z) characterizes the unique maximum.
    iv.dps=35
    ell=iv.ln(2)
    z=iv.mpf(['.096','0.097'])
    h=lambda z:-z*iv.ln(z)-(1-z)*iv.ln(1-z)
    def f(z):return iv.ln((1-z)/z)-4*ell*(1-2*z)
    # refine the small probability coordinate without dependence on machine roots
    za=iv.mpf('.096');zb=iv.mpf('.097')
    assert f(za)>0 and f(zb)<0
    for _ in range(25):
        mz=(za+zb)/2
        if f(mz)>0:za=mz
        else:zb=mz
    z=iv.mpf([za.a,zb.b])
    crit=h(z)/(4*ell)-z*(1-z)
    assert crit<iv.mpf('.027263')
    # The supporting line is a global upper bound on the two entropy branches.
    wlo=iv.mpf(lo.numerator)/lo.denominator
    gap=4*ell*(crit-wlo)
    assert gap<0
    print('critical',crit,'upper on averaged G',gap)
if __name__=='__main__':run()
