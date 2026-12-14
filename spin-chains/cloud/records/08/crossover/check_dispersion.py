"""Modified hopping H/J = -A-gamma*A*A, checked by independent sine transforms."""
import csv
from pathlib import Path
from math import pi
import numpy as np
from scipy.fft import dst, next_fast_len

def exact(ell,theta,gamma,factor=1):
    # Type-I DST is the exact sine spectral propagator on a finite open chain.
    # Increase the length with theta and repeat with twice as many modes.
    n = factor*next_fast_len(int(max(256,8*(1+4*abs(gamma))*theta+ell)))
    k = pi*np.arange(1,n,dtype=float)/n
    e = -2*np.cos(k)-4*gamma*np.cos(k)**2
    w = np.sqrt(8/5)*np.sin(k)**3
    psi = dst(w*np.exp(-1j*e*theta),type=1)[:ell]/n
    return np.vdot(psi,psi).real

def leading(ell,theta,gamma):
    result = 0.
    for h in (2*(1+4*gamma),2*(1-4*gamma)):
        lam=h*theta
        result += 2*(8/5)/pi*(ell**7/(7*lam**7)+3*ell**3/lam**5)
    return result

if __name__ == '__main__':
    out=Path(__file__).with_name('dispersion_checks.csv')
    with out.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('gamma','ell','theta','spectral','double_grid','relative_grid_difference','joint','relative_asymptotic_error'))
        for gamma in (0.,.10,.18):
            for ell in (16,32,64,128):
                theta=ell**2/2
                x1=exact(ell,theta,gamma);x2=exact(ell,theta,gamma,2);x=leading(ell,theta,gamma)
                w.writerow((gamma,ell,theta,x1,x2,abs(x2/x1-1),x,x1/x-1))
                print(gamma,ell,f'{x1/x-1:.6f}',f'{abs(x2/x1-1):.3g}')
