"""Recompute numerical witnesses singled out in review using ordinary fractions."""
from fractions import Fraction as F
from pathlib import Path
from math import sqrt, isclose
import csv

ROOT=Path(__file__).resolve().parent

def verify_nodes():
    breaks=[F(0), F(1,16), F(5,16), F(1,2), F(3,5), F(4,5), F(1)]
    slopes=[(F(4,5),F(8,5)),(F(9,10),F(13,10)),(F(6,5),F(2,5))]*2
    def integral(t):
        total=[F(0),F(0)]
        for l,h,(u,v) in zip(breaks,breaks[1:],slopes):
            width=max(F(0),min(t,h)-l)
            total[0]+=width*u
            total[1]+=width*v
        return tuple(total)
    with (ROOT/"results/secant_design_example.csv").open() as f:
        recorded=[(F(row["theta"]),F(row["cumulative_a"]),F(row["cumulative_b"]))
                  for row in csv.DictReader(f)]
    assert [(t,*integral(t)) for t in breaks]==recorded
    for t in (F(0),F(1,2),F(1)):
        assert integral(t)==(t,t)
    for l,h,intercept in [(breaks[1],breaks[2],-F(1,52)),(breaks[4],breaks[5],F(8,65))]:
        a,b=integral(l);u,v=integral(h)
        assert (u-a)/(v-b)==F(9,13)
        assert a-F(9,13)*b==intercept
    ap,bp=integral(F(19,96));aq,bq=integral(F(83,120))
    assert bp==(1-ap)/3==F(53,192)
    assert 1-bq==aq/3==F(53,240)
    assert bp/(1-bq)==F(5,4)
    for rho,p,q in [(F(29,17),F(5,16),F(3,5)),(F(19,2),F(1,16),F(4,5))]:
        ap,bp=integral(p);aq,bq=integral(q)
        assert ap+rho*bp==1 and aq+rho*bq==rho and bp/(1-bq)==F(5,4)

def verify_bounds():
    # h'' is a concave quadratic, symmetric about its vertex at 1/2.
    h_second=lambda x:-F(8,45)*(48*x*x-48*x+11)
    assert [h_second(F(x)) for x in (0,F(1,2),1)]==[-F(88,45),F(8,45),-F(88,45)]
    assert 3*F(1,5)-3*F(8,45)==F(1,15)
    assert 3*F(11,15)-F(88,45)==F(11,45)
    with (ROOT/"results/copper_silicon.csv").open() as f:
        row=next(r for r in csv.DictReader(f) if r["interpolation"]=="pchip")
    ratio=sqrt(float(row["feasible_R"])/float(row["matched_R"]))
    eps=(ratio-1)/(ratio+1)
    assert isclose(eps,float(row["delta_fixed_geometries"]),rel_tol=1e-12)
    assert F(2037,100000)<eps<F(2038,100000)
    with (ROOT/"results/profiles.csv").open() as f:
        rows={r["profile"]:r for r in csv.DictReader(f)}
    for case,value in [("sine",1.5),("cubic",37/23),("tanh",1.8438937207812789)]:
        assert isclose(float(rows[case]["R_3"]),value,rel_tol=2e-12)
    guarantee=float(rows["square"]["R_2_7"])
    for key in ["R_2_7","R_3","R_3_3"]:
        assert isclose(float(rows["optimal_flat"][key]),guarantee,rel_tol=2e-12)
    assert round(float(rows["square"]["R_3"])-guarantee,6)==.095192
    limits=(F(29,17),F(19,2));factor=(1+F(2,5))/(1-F(2,5))
    assert (4/factor,4*factor)==(F(12,7),F(28,3))
    assert limits[0]<=4/factor<=4*factor<=limits[1]
    return eps

if __name__=="__main__":
    verify_nodes()
    eps=verify_bounds()
    print("All review checks passed.")
    print(f"Fixed-geometry ranking threshold: {100*eps:.8f}%")
