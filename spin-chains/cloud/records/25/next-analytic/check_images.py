"""Check the exact half-line image formula against finite Jacobi evolutions."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import jv

n=450
grid=np.arange(n)
times=(0.8,7,35,95)
sites=(0,1,6,20)
tail=np.arange(100)
def kernel(j,t):
    return np.exp(-1j*t)*(1j**j)*jv(j,t)
def free(d,t):
    return kernel(0,t)+2*np.sum(kernel(np.arange(1,d+1),t))
for h in (1,-1):
    diagonal=np.ones(n)
    diagonal[0]=0.5+h
    diagonal[-1]=0.5
    energy, v=eigh_tridiagonal(diagonal,-0.5*np.ones(n-1))
    coeff=v.T@np.ones(n)
    error=0.0
    for t in times:
        exact=v@(np.exp(-1j*t*energy)*coeff)
        for d in sites:
            image=free(d,t)
            if h == -1:
                image += (4/3)*(3.0**(-d))*np.exp(2j*t/3)-(4/3)*np.sum(3.0**(-tail)*kernel(d-tail,t))
            error=max(error,abs(exact[d]-image))
    print(h,'max absolute discrepancy',f'{error:.3g}')
