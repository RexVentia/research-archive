"""Certified ending from a specified theta=195 MPS (and a reduced-state neighbourhood)."""
from replay import *
from math import comb,factorial
p_state={'A':2,'B':1}
# Re-use archive's state-independent nested commutator constants.
def split(n,S,t):
    simple=F(t,S*S)*((n-2)*(F(434,24000)+F(584,12000))+F(501,24000)+F(652,12000))
    if '--cluster' not in sys.argv:return simple
    from local_bounds import cluster_strang, verify_sharp_commutators
    assert verify_sharp_commutators()
    return min(simple,cluster_strang(n,S,F(t)))
def tail_H(d,R,T=5):
    L=R-d
    return F(T**L,2*factorial(L))/(1-F(T,L+1))
def tail_circuit(d,R,T=5,S=80):
    L=R-d
    return F(comb(2*S*T+L-1,L),2*(2*S)**L)/(1-F(2*S*T+L,2*S*(L+1)))
def cost(d,R=54,S=80):
    # Compare both circuits to their prefix versions for T=5.
    return split(R,S,5)+tail_H(d,R)+tail_circuit(d,R,S=S)
def sqrtlow(x):
    return F(math.isqrt(x.numerator*10**28//x.denominator),10**14)
def below(x):
    return F((x*10**9).__floor__(),10**9)
def above(x):
    return F((x*10**9).__ceil__(),10**9)
def load2(tag):
    # Absolute output centre uncertainties from contraction, polar conventions, formula and print.
    eps=F(1,10**5)
    data={}
    with (ROOT/(tag+'suf.csv')).open() as rd:
        for r in csv.DictReader(rd):
            if F(r['theta'])!=200:continue
            y=F(r['occupation']);eig=F(r['small_eigenvalue'])
            el=max(0,eig-eps);eh=min(F(1,2),eig+eps)
            v=min(k*(1-k) for k in (y-eps,y+eps))
            c=sqrtlow(max(0,v-eh*(1-eh)))
            data[int(r['d'])]=(el,c)
    return data
def normalized_q(v):
    n,g=float(v).as_integer_ratio()
    return ceiling(n*WEIGHT*RATIO.numerator*10000000001,g*RATIO.denominator*10000000000)
def splitcosts(tag,S=80):
    rec=np.fromfile(ROOT/(tag+'suf.bin'),np.dtype([('step','<i4'),('j','<i4'),('e','<f8')]))
    assert len(rec)==2*286*5*S and rec[-1]['step']==200*S
    rows=rec['e'].reshape(10*S,286)
    nominal=sum(root(sum(normalized_q(e) for e in xs)) for xs in rows)
    return F(nominal,WEIGHT)+F(3*len(rec),10**9)
def main():
    suffix='52' if '--52' in sys.argv else ''
    R=int(sys.argv[sys.argv.index('--R')+1]) if '--R' in sys.argv else 54
    S=64 if suffix else 80
    assert 33<=R<=287
    centres={s:load2(s+suffix) for s in p_state}
    cmp={s:splitcosts(s+suffix,S) for s in p_state}
    print('global compressed (ray/trace) radii', {s:float(v) for s,v in cmp.items()})
    base=ROOT.parent/'next-certs/next-shell/refined_sites.csv'
    if not base.exists():base=ROOT/'refined_sites.csv'
    parents={int(r['site']):F(r['m_hi']) for r in csv.DictReader(base.open())}
    def sphere_lower(x,P):
        # P=sin(alpha); augmented one-site directions make an angle <= 2 alpha.
        return max(0,x*(1-2*P**2)-2*P*sqrtup(1-P*P)*sqrtup(1-x*x))
    def sqrtup(x):
        return sqrtlow(x)+F(1,10**14)
    suffix=suffix+('_cluster' if '--cluster' in sys.argv else '')
    label='exact_suffix'+suffix+(str(R) if R!=54 else '')+'.csv'
    budgets=[]
    with (ROOT/label).open('w',newline='') as f:
        out=csv.writer(f);out.writerow(['d','R','local_field_radius','m_at_zero','gain_at_zero','prefix_T_for_sign','prefix_T_for_gain'])
        for d in range(14,28):
            # eta input region is fixed: [0,54). One more tail per compared true half-line state;
            # their evolutions restricted to R are at distance <= initial T_R.
            comparison=cost(d,R,S=S)
            V=F(1,2)*F(5**(287-d),factorial(287-d))/(1-F(5,288-d))
            # Baseline numerical circuit vs continuous H of surrogate: cost includes both cut tails.
            # Actual-vs-surrogate: T_R + 2 * one physical tail, triangle inequality.
            trace=comparison+V+2*tail_H(d,R)
            el=centres['A'][d][0]
            det_dir=sphere_lower(2*sqrtlow(el*(1-el)),cmp['A'])
            elow=max(0,(1-sqrtup(1-det_dir**2))/2)
            clow=sphere_lower(2*centres['B'][d][1],cmp['B'])/2
            def margin(dist):
                el=max(0,elow-trace-dist)
                coh=max(0,clow-trace-dist)
                return el*(1-el)+coh*coh-F(1,4)
            parent=parents[max(7,min(13,d//2))]
            def tolerance(req):
                if margin(0)<=req:return 0
                lo,hi=0,500000
                while hi-lo>1:
                    mid=(hi+lo)//2
                    if margin(F(mid,10**6))>req:lo=mid
                    else:hi=mid
                return lo
            if R==54:
                for unit in [0,1,2,5,10,20,25,30]:
                    at=margin(F(unit,1000))
                    budgets.append((unit,d,float(below(at)),float(above(-2*at)) if at>0 else '',float(below(at-parent))))
            row=(d,R,float(above(comparison+2*tail_H(d,R)+V)),float(below(margin(0))),float(below(margin(0)-parent)),tolerance(0)/1e6,tolerance(parent)/1e6)
            out.writerow(row)
            if d in [14,21,27]:print(row)
    if R==54:
        with (ROOT/('prefix_budget'+suffix+'.csv')).open('w') as f:
            w=csv.writer(f);w.writerow(['uniform_block_T_in_0p001','d','m_lower','G_upper_nat_if_applicable','gain_lower']);w.writerows(budgets)
        with (ROOT/label).open() as src,(ROOT/('entropy_witness'+suffix+'.csv')).open('w') as dst:
            w=csv.writer(dst);w.writerow(['d','m_lower_when_prefix_T_zero','G_upper_nat_when_prefix_T_zero'])
            for row in csv.DictReader(src):
                z=F(row['m_at_zero']);w.writerow([row['d'],float(z),float(-2*z)])

if __name__=='__main__':main()
