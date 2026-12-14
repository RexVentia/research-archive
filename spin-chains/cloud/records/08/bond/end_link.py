"""Check a two-bound-state example with an end coupling g, and plot the study figures."""
from pathlib import Path
import csv
from fractions import Fraction
import numpy as np
from scipy.integrate import quad
from scipy.special import xlogy

ROOT = Path(__file__).resolve().parent
def bound_check():
    g2 = 33/16
    energy = g2/np.sqrt(g2-1)
    b = 1-1/(g2-1)
    def density(e):
        return g2*np.sqrt(max(0,4-e*e))/(2*np.pi*(g2*g2+(1-g2)*e*e))
    def amplitudes(t):
        even = 2*quad(density,0,2,weight='cos',wvar=t,epsabs=5e-11,limit=500)[0]
        odd = 2*quad(lambda e:e*density(e)/np.sqrt(g2),0,2,weight='sin',wvar=t,epsabs=5e-11,limit=500)[0]
        return b*np.cos(energy*t)+even, b*energy/np.sqrt(g2)*np.sin(energy*t)+odd
    assert abs(amplitudes(0)[0]-1)<1e-10
    bounds=[b*b, b*b*(2-b)]
    threshold=(.00533373,.00533374)
    assert bounds[0]<threshold[0]<threshold[1]<bounds[1]
    with (ROOT/'bounds.csv').open('w') as out:
        writer=csv.writer(out); writer.writerow(['period_number','extremum','theta','x','limiting_envelope'])
        for n in (100,1000,10000,100000):
            for i in (0,1):
                theta=(n+i/2)*np.pi/energy
                f,h=amplitudes(theta)
                writer.writerow([n,['min','max'][i],theta,f*f+h*h,bounds[i]])
    print('Asymptotic envelope:',Fraction(1,289),Fraction(33,4913))
if __name__=='__main__':
    bound_check()
