"""Planning only: float cap estimates omit volume, coordinate rounding and rotation drift."""
import csv
from fractions import Fraction as F

import numpy as np
from scipy.special import xlogy
from evolve29 import HERE

angles=np.linspace(0,2*np.pi,721)


def entropy(r):
    q=(1-np.clip(r,-1,1))/2
    return -xlogy(q,q)-xlogy(1-q,1-q)


def gap(coords,radius):
    z,b=coords
    v=np.array([z,b,np.sqrt(1-z*z-b*b)])
    u=np.array([b,-z,0])/np.hypot(z,b)
    a=2*np.arcsin(radius)
    circle=v[:,None]*np.cos(a)+np.sin(a)*(u[:,None]*np.cos(angles)+np.cross(v,u)[:,None]*np.sin(angles))
    return entropy(circle[0])-entropy(np.hypot(circle[0],circle[1]))


def main():
    runs={}
    for p in (1,2):
        with (HERE/f'screen_{p}.csv').open() as f:
            runs[p]={F(r['t']):r for r in csv.DictReader(f)}
    with (HERE/'screen_estimates.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['t','d','center_G','frozen_radius_upper_estimate','continued_upper_estimate'])
        for t in sorted(runs[1].keys() & runs[2].keys()):
            for d in (29,30):
                total=np.zeros(3)
                for p,radius,slope in ((2,.03649,.00070),(1,.01641,.00031)):
                    r=runs[p][t]
                    c=1-2*float(r[f'y{d}']),2*float(r[f'u{d}'])
                    sign=1 if p==2 else -1
                    for j,e in enumerate((0,radius,radius+slope*float(t-135))):
                        total[j]+=np.max(sign*gap(c,e))
                w.writerow([t,d,*total])


if __name__=='__main__':
    main()
