"""Exact sine spectral quadrature and the degenerate upper-band-edge prediction."""
import csv, math
from pathlib import Path
import numpy as np

def retention(t, n, ell=3):
    k=np.arange(1,n)*np.pi/n
    c=4/np.sqrt(10)
    W=c*np.sin(k)**3
    E=1-(1+np.cos(k))**2
    wavefunction = W*np.exp(-1j*t*E)
    vector = (2/n)*np.array([np.dot(np.sin(j*k), wavefunction) for j in range(1,ell+1)])
    return np.vdot(vector,vector).real
def main():
    scale=(4/math.sqrt(10)*4**1.25*math.gamma(1.25)/(2*math.pi))**2*14
    ps=Path(__file__).resolve().parent
    with (ps/'quartic_edge.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['theta','nodes','fixed_block3','asymptotic','relative_difference','two_grids_relative_difference'])
        for t in (64,256,1024,4096,16384,65536):
            n=8*t
            x=retention(t,n)
            x2=retention(t,2*n)
            a=scale*t**-2.5
            row=[t,n,x2,a,x2/a-1,x/x2-1]
            writer.writerow(row)
            print(row)
if __name__=='__main__':
    main()
