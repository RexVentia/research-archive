"""Check two signs admitted by the one-site error balls and the gain needed at one time.
Run against the archived baseline by setting XXX_BASE and XXX_STUDY or use the supplied replay.
"""
import csv, json, os, sys
from fractions import Fraction as F
from pathlib import Path
from math import cos, sin, asin, sqrt, pi
from scipy.special import xlogy
import numpy as np
root=Path(__file__).resolve().parents[1]
os.environ.setdefault('XXX_BASE',str(root/'large'))
sys.path.insert(0,os.environ.get('XXX_STUDY',str(root/'original/research/latest_evidence/study')))
from retime import choose,cf,up,down,decimal
from decide import sqrtb, entropy, floorD,ceilD
out=Path(__file__).resolve().parent
t=F(267,2); d=28; pieces=600
def center(row):
    return (1-2*F(row['y28']),2*F(row['u28']))
def candidate(z,b,e,sgn,factor):
    v=np.array([float(z),float(b),sqrt(float(1-z*z-b*b))])
    x=np.cross(v,[0.,0.,1.]);x/=np.linalg.norm(x)
    w=np.cross(v,x);a=np.linspace(0,2*pi,4097)
    angle=2*asin(float(factor*e))
    Z,B,M=v[:,None]*cos(angle)+sin(angle)*(x[:,None]*np.cos(a)+w[:,None]*np.sin(a))
    h=lambda y:-xlogy(y,y)-xlogy(1-y,1-y)
    G=h((1-Z)/2)-h((1-np.sqrt(1-M*M))/2)
    k=np.argmax(sgn*G)
    return F(round(Z[k]*10**7),10**7),F(round(B[k]*10**7),10**7)
def smallent(x):
    x=min(x,1-x);return entropy(floorD(x))[0],entropy(ceilD(x))[1]
def de(z,b):
    r,R=sqrtb(z*z+b*b)
    lo,hi=smallent((1-z)/2)
    return lo-smallent((1-r)/2)[1], hi-smallent((1-R)/2)[0]
def fidelity_lower(x,y,z,b):
    # Printed Bloch components x,y have error <= 2e-6 separately.
    tol=F(2,10**6)
    w=sqrtb(1-(abs(x)+tol)**2-(abs(y)+tol)**2)[0]
    u=sqrtb(1-z*z-b*b)[0]
    wmax=sqrtb(1-max(F(0),abs(x)-tol)**2-max(F(0),abs(y)-tol)**2)[1]
    umax=sqrtb(1-z*z-b*b)[1]
    dc=max(abs(w-umax),abs(wmax-u))
    return 1-((abs(x-z)+tol)**2+(abs(y-b)+tol)**2+dc**2)/4
def main():
    group={};record={}
    for p in (2,1):
        e,name,row,_=choose(p,t,d); z,b=center(row);v=cf.volume(114,d,t,p)
        group[p]=(e,name,row,z,b,v)
        record[str(p)]={'radius_upper':decimal(up(e)),'radius_full':str(e),'branch':name,'z_center':str(z),'b_center':str(b),'volume_upper':decimal(up(v))}
    print('sources',[(p,record[p]['branch'],record[p]['radius_upper']) for p in record],flush=True)
    scales=[F(0),F(7,10),F(73,100),F(74,100),F(75,100),F(76,100),F(77,100),F(78,100),F(1)]
    bounds=[]
    for s in scales:
        ab=[]
        for p in (2,1):
            e,name,row,z,b,v=group[p];radius=s*e
            cf.core.fine.radius=lambda *_:radius
            lo,hi=cf.core.fine.asym(row,114,1,d,pieces=pieces)
            pad=cf.entropy_padding(row,p,d,radius,v)
            ab.append([lo-pad,hi+pad])
        r=[str(s),decimal(down(ab[0][0]-ab[1][1])),decimal(up(ab[0][1]-ab[1][0]))]
        print('bound',r,flush=True);bounds.append(r)
    wit=[]
    for scale,inside in [(F(1),F(0)),(F(1),F(97,100)),(F(78,100),F(779,1000)),(F(77,100),F(769,1000)),(F(76,100),F(759,1000))]:
        uu=[]
        for p,sgn in [(2,1),(1,-1)]:
            e,n,row,z,b,v=group[p]
            a,c=(z,b) if inside==0 else candidate(z,b,e,sgn,inside)
            fl=fidelity_lower(z,b,a,c)
            assert 0<=1-a*a-c*c and fl>=1-(scale*e)**2,(scale,p,float(fl-(1-(scale*e)**2)))
            l,h=de(a,c)
            uu.append([a,c,l,h,fl-(1-(scale*e)**2)])
        w=[str(scale),str(inside),*[str(x) for v in uu for x in v[:2]],decimal(down(uu[0][2]-uu[1][3])),decimal(up(uu[0][3]-uu[1][2])),*[decimal(down(v[4])) for v in uu]]
        print('witness',w,flush=True);wit.append(w)
    with (out/'cap28.json').open('w') as f:json.dump({'theta':str(t),'site':d,'inputs':record,'intervals':bounds,'witnesses':wit,'pieces':pieces},f,ensure_ascii=False,indent=2)
if __name__=='__main__':main()
