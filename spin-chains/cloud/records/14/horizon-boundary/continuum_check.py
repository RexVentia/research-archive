"""Independent Fourier quadrature in the squared-distance variable."""
import csv
import numpy as np
from math import sqrt,exp,tanh
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import brentq
def a(u):
    if u==0: return 1.
    r=exp(-u)
    return (2*r/(1+r*r))*tanh(u)/u
def I(s,t):
    def f(y): return 2**(s/2-1)*y**(s/2-1)*a(sqrt(2*y))
    if t==0: return complex(quad(f,0,np.inf,epsabs=1e-11,epsrel=1e-12)[0],0)
    return complex(quad(f,0,np.inf,weight='cos',wvar=t,epsabs=2e-11,limit=300,limlst=300)[0],
              -quad(f,0,np.inf,weight='sin',wvar=t,epsabs=2e-11,limit=300,limlst=300)[0])
def G(t): return (I(4,t)*I(8,t).conjugate()).real
if __name__=='__main__':
    root=Path(__file__).parent
    probes=[0.,.01,.025,.05,.075,.1,.15,.25,.35,.5,.75,1,2,4,10]
    with (root/'continuum.csv').open('w', newline='') as f:
        w=csv.writer(f); w.writerow(['scaled_time','I4_re','I4_im','I8_re','I8_im','orientation_contrast'])
        old=None
        for t in probes:
            a4,a8=I(4,t),I(8,t)
            g=(a4*a8.conjugate()).real
            w.writerow([t,a4.real,a4.imag,a8.real,a8.imag,g])
            print(t,g)
            if old is not None and old[1]*g<0: print('crossing:',brentq(G,old[0],t))
            old=(t,g)
