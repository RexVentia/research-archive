from fractions import Fraction as Q
from pathlib import Path
import sys, numpy as np, csv
from math import sqrt, atan2, sin, cos, log
from scipy.optimize import minimize_scalar
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'work24'))
from latecheck import read,radius
def h(x):
    return -x*log(x)-(1-x)*log(1-x)
def point(row,E,sign,phi,d=24):
    a=abs(1-2*float(row[f'y{d}']));b=2*float(row[f'u{d}']);c=sqrt(1-a*a-b*b)
    v=np.array([a,b,c]);u=np.array([0,c,-b]);u/=np.linalg.norm(u);w=np.cross(v,u)
    ang=2*np.arcsin(E*(1-E*E/8)) # initial budget Euclidean vector global implies lifted chord<=2E·sqrt(1−E²/4) or 2E etc
    vv=cos(ang)*v+sign*sin(ang)*(cos(phi)*u+sin(phi)*w)
    a1,b1,c1=vv
    return h((1+a1)/2)-h((1+sqrt(1-c1*c1))/2),v,vv
def main():
    A,B=read(2),read(1)
    for t in sorted(set(A)&set(B)):
        try:
            R=[float(radius(rs[t],t,p)) for rs,p in ((A,2),(B,1))]
            qs=[]
            for rs,r,sign in zip((A,B),R,(1,-1)):
                f=lambda angle: -sign*point(rs[t],r,sign,angle)[0]
                z=minimize_scalar(f,bounds=(-1,1),method='bounded')
                qs.append((point(rs[t],r,sign,0)[0],-sign*z.fun,z.x))
            print(float(t),*(round(z,8) for z in [qs[0][0]-qs[1][0],qs[0][1]-qs[1][1],qs[0][2],qs[1][2],*R]))
        except ValueError:continue
if __name__=='__main__':main()
