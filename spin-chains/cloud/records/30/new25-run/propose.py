"""Floating-point search for candidate times; all reported signs must pass confirm.py."""
from functools import cache
import sys, numpy as np
from scipy.special import xlogy
from confirm import branch,folder,F,verified_start
def entropy(x):
    x=np.minimum(1,np.maximum(0,x))
    return -xlogy(x,x)-xlogy(1-x,1-x)
def optimize(r,d,e,upper):
    a=abs(1-2*float(r[f'y{d}']));b=2*float(r[f'u{d}']);c=np.sqrt(max(0,1-a*a-b*b))
    x=np.array([a,b,c]);v=np.array([-b,a,0]);v/=np.linalg.norm(v);w=np.cross(x,v)
    phi=np.arange(0,130)*np.pi/65
    # Local Bures chord used by the exact search is at most 2e.
    cs=1-2*e*e;si=np.sqrt(1-cs**2)
    spheres=cs*x[:,None]+si*(v[:,None]*np.cos(phi)+w[:,None]*np.sin(phi))
    zz,_,c=spheres;dd=entropy((1-zz)/2)-entropy((1-np.sqrt(np.maximum(0,1-c*c)))/2)
    return np.max(dd) if upper else np.min(dd)
def main(d,guess,top):
    dic={}
    for p in (2,1):
        dic[p]={};saving=(float(verified_start(p))-guess if p==2 and guess>0 else 0.)
        for first in ('100','old','120','132','28'):
            rec,rad=branch(first,p)
            for t,r in rec.items():
                if t<110 or t>138:continue
                e=float(rad(r,t))-saving
                val=optimize(r,d,e,p==2)
                old=dic[p].get(t)
                if old is None or (p==2 and val<old[0]) or (p==1 and val>old[0]):dic[p][t]=(val,first)
    res=sorted((dic[2][t][0]-dic[1][t][0],t,dic[2][t][1],dic[1][t][1]) for t in dic[2].keys()&dic[1].keys())
    for z in res[:top]:print(float(z[0]),str(z[1]),z[2],z[3])
if __name__=='__main__':main(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
