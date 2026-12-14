"""Independent high-precision checks for the measured entropy and full-line XX asymptotics."""
import csv
from pathlib import Path

import mpmath as mp
from scipy.special import jv
import numpy as np

OUT = Path(__file__).resolve().parents[1] / 'data'


def h(q):
    return -(q*mp.log(q) if q else 0) - ((1-q)*mp.log1p(-q) if q != 1 else 0)


def entropies(p, u, x):
    rho = mp.matrix([[1-p*x, mp.sqrt(u*x)], [mp.sqrt(u*x), p*x]])
    eig = mp.eigsy(rho,eigvals_only=True)
    small = max(mp.mpf(0),eig[0])
    von = h(p*x)-h(small)
    diagonal_purity = (1-p*x)**2+(p*x)**2
    renyi = mp.log((eig[0]**2+eig[1]**2)/diagonal_purity)
    return von, renyi


def main():
    mp.mp.dps = 85
    pa,pb,u = map(mp.mpf,('0.1','0.5','0.09'))
    with (OUT/'observable_check.csv').open('w',newline='') as file:
        out=csv.writer(file); out.writerow(('epsilon','x_star','common_von_neumann','D_at_half','D2_at_half','D2_at_one'))
        for eps in map(mp.mpf,('0.01','0.0325')):
            def gap(x, index=0):
                return entropies(pa,u,x)[index]-entropies(pb,u+eps,x)[index]
            y=mp.findroot(lambda Y: gap(mp.exp(-Y))*mp.exp(Y),(2,23))
            x=mp.exp(-y)
            vals=(eps,x,entropies(pa,u,x)[0],gap(x/2),gap(x/2,1),gap(mp.mpf(1),1))
            assert abs(gap(x)) < mp.mpf('1e-70') and all(v < 0 for v in vals[3:])
            out.writerow([mp.nstr(v,24) for v in vals])
    with (OUT/'xx_bulk_envelope.csv').open('w',newline='') as file:
        out=csv.writer(file);out.writerow(('radius','theta','theta_times_retention','envelope_prediction'))
        for m in (1,2,5):
            j=np.arange(-m,m+1); ne=sum(j%2==0);no=len(j)-ne
            for phase in (0,np.pi/2):
                for n in (100,1000,10000):
                    theta=(n*np.pi+phase+np.pi/4)/2
                    value=theta*np.sum(jv(j,2*theta)**2)
                    target=(ne*np.cos(phase)**2+no*np.sin(phase)**2)/np.pi
                    assert abs(value-target)<3*m**4/theta**2
                    out.writerow([m,theta,value,target])

if __name__ == '__main__':
    main()
