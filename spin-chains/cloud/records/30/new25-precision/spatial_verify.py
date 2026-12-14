"""Outward interval verification for the weighted three-site half-line gap.

Run block_read.py and joint_dual.py to regenerate the small input tables, or
use the included tables. Candidates are rounded to a rational Hermitian filter.
"""
from pathlib import Path
from fractions import Fraction as F
import sys,json,itertools
from mpmath import iv
iv.dps=40
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'work24'))
import sharp_gap as sg
sg.enable();lc=sg.lc
def nn(x):return iv.mpf(str(x))
def cpl(x=0,y=0):return iv.mpc(x,y)
def dagger(A):return iv.matrix([[cpl(A[j,i].real,-A[j,i].imag) for j in range(A.rows)] for i in range(A.cols)])
def real_tr(A):return sum(A[j,j].real for j in range(A.rows))
def kron(A,B):
    return iv.matrix([[A[i//B.rows,j//B.cols]*B[i%B.rows,j%B.cols] for j in range(A.cols*B.cols)] for i in range(A.rows*B.rows)])
def mag2(x):return x.real**2+x.imag**2
def frob(A):return iv.sqrt(sum(mag2(x) for x in A))
def atanh(x):return iv.log((1+x)/(1-x))/2
def h(x):
    a=(1+x)/2;b=(1-x)/2
    return -a*iv.log(a)-b*iv.log(b)
def smat(A):return iv.matrix([[cpl(a) for a in row] for row in A])
def asinterval(x):return iv.mpf([x.a,x.b])
def pack(x):return [float(x.a),float(x.b)]
sx=smat([[0,1],[1,0]]);sz=smat([[1,0],[0,-1]])
sy=iv.matrix([[cpl(),cpl(0,-1)],[cpl(0,1),cpl()]])
q=[[kron(iv.eye(2**j),kron(s,iv.eye(2**(2-j)))) for s in [sx,sy,sz]] for j in range(3)]
def verify(a,b,p,trace_error=nn('0.00000002'),weights=(17,10,5),checked_radius=None):
    s=a['sign'];w=[nn(x)/sum(weights) for x in weights]
    assert s==(1 if p==2 else -1)
    # Each real/imag component of the exact normalized reference is enclosed.
    uncertainty=iv.mpf([-trace_error.b,trace_error.b])
    tab=iv.matrix([[cpl(nn(b['re'][i][j])/10**13+uncertainty,
                        nn(b['im'][i][j])/10**13+uncertainty)
                    for j in range(8)] for i in range(8)])
    # Symmetrise a matrix rounded to a fixed rational grid. Every entry is an
    # exact rational real/imag number up to interval-library rounding.
    scale=10**12
    filt=iv.matrix([[cpl(nn(round(a['rT'][i][j]*scale))/scale,nn(round(a['iT'][i][j]*scale))/scale) for j in range(8)] for i in range(8)])
    filt=(filt+dagger(filt))/2
    C=filt*tab*filt
    norm=iv.sqrt(real_tr(C))
    R=C/(norm**2)
    v=[[real_tr(R*X) for X in row] for row in q]
    r=[iv.sqrt(sum(x**2 for x in y)) for y in v]
    k=[atanh(t)/t for t in r]
    val=s*sum(wi*(h(y[2])-h(t)) for wi,y,t in zip(w,v,r))
    grad=[[kk*x for x in y] for kk,y in zip(k,v)]
    for i,y in enumerate(v):grad[i][2]-=atanh(y[2])
    O=iv.zeros(8);op=nn(0)
    for ww,gs,qs in zip(w,grad,q):
        for gg,qq in zip(gs,qs):O+=s*ww*gg*qq
        op+=ww*iv.sqrt(sum(g*g for g in gs))
    M=nn(round(a['L']*scale))/scale
    nu=nn(round(a['nu']*scale))/scale
    cap=nn(a['e'])
    if checked_radius is None:checked_radius=lc.radius(lc.read(p)[F(120)],F(120),p)
    assert checked_radius<F(str(a['e']))
    cmin=iv.sqrt(1-cap**2)
    curv=sum(2*ww*gg for ww,gg in zip(w,k)) if s==1 else nn(0)
    denom=M-curv-op
    assert nu>0
    overlap=real_tr(tab*filt)/norm
    resid=frob((O-M*iv.eye(8))*filt/norm+nu*iv.eye(8))
    if denom>0:
        rem=resid**2/denom
    else:
        umax=iv.sqrt(2*(1-cmin))+iv.sqrt(2*(1-overlap))
        neg=iv.mpf([0,max(0,(-denom).b)])
        rem=2*resid*umax+neg*umax**2
    capval=val+2*nu*(overlap-cmin)+rem
    print('p,objective_enclosure,max_bound,curvature_gap,resid,overlap excess',p,
          pack(val),pack(capval),pack(denom),pack(resid),pack(overlap-cmin),flush=True)
    return capval
def run():
    args=json.loads((here/'dual_input.json').read_text())
    rho=json.loads((here/'block_rho.json').read_text())
    cap=sum(verify(a,b,p) for a,b,p in zip(args,rho,[2,1]))
    tail=F(0)
    for w,d in zip([17,10,5],range(25,28)):
        cut=lc.localcut(F(120),d)
        tail+=F(w,32)*4*lc.entropy(lc.ceilD(cut))[1]
    cap+=nn(tail.numerator)/nn(tail.denominator)
    print('tail, weighed bound',float(tail),pack(cap),flush=True)
    assert cap<nn('-0.00070')
if __name__=='__main__':run()
