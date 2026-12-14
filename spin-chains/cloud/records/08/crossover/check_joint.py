"""Cross-check asymptotic retention using stable exact Bessel identities."""
from pathlib import Path
from math import comb, factorial, pi
import csv
import numpy as np
from scipy.special import beta, jv, jvp

def retention(m, length, lam):
    j = np.arange(1, length + 1, dtype=float)
    z = lam
    # (E+E^{-1})^m J_j(z) = A_m J_j(z) + B_m J'_j(z).
    # Derived algebraically using J_{j-1}+J_{j+1}=2jJ_j/z.
    if m == 1:
        a, b = 2*j/z, 0.
    elif m == 3:
        a, b = 8*j*(j**2+2)/z**3, -24*j/z**2
    elif m == 5:
        a = 32*j*(j**4+35*j**2-15*z**2+24)/z**5
        b = -320*j*(j**2+5)/z**4
    else:
        raise ValueError('The exact formulas supplied here cover m=1,3,5')
    norm_sq = pi/(2*beta(m+.5,.5))
    amplitudes = 2*np.sqrt(norm_sq)/2**m*(a*jv(j,z)+b*jvp(j,z))
    return float(np.dot(amplitudes,amplitudes))

def joint(m, length, lam):
    coeff = np.zeros(m+1, dtype=complex)
    for n in range((m+1)//2):
        coeff[m-2*n] = factorial(m)*(-1j)**n/(2**n*factorial(n)*factorial(m-2*n))
    squared = np.convolve(coeff,coeff.conj()).real
    u = length/np.sqrt(lam)
    integral = sum(c*u**(p+1)/(p+1) for p,c in enumerate(squared))
    return 2/beta(m+.5,.5)*lam**(-m-.5)*integral

def direct(m, length, lam):
    j=np.arange(1,length+1)
    total=sum(comb(m,k)*jv(j+m-2*k,lam) for k in range(m+1))
    norm_sq=pi/(2*beta(m+.5,.5))
    return float((4*norm_sq/4**m)*np.dot(total,total))

if __name__ == '__main__':
    rows=[]
    for m in (1,3,5):
        for length in (8,16,32,64,128,256,512):
            # Compare exact Bessel recurrence with independent image sum
            # before the latter suffers catastrophic cancellation.
            for z in (3.,11.,22.):
                assert abs(retention(m,min(length,10),z)-direct(m,min(length,10),z))<8e-14
            for exponent in (1.5,2.,2.5):
                lam=length**exponent
                x=retention(m,length,lam); asym=joint(m,length,lam)
                rows.append((m,length,exponent,lam,x,asym,x/asym-1))
    out=Path(__file__).with_name('joint_checks.csv')
    with out.open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(('m','ell','power_lambda_of_ell','lambda','exact_bessel','asymptotic','signed_relative_error'))
        writer.writerows(rows)
    for m in (1,3,5):
        for length in (32,128,512):
            print(m,length,[round(abs(a[-1])*100,4) for a in rows if a[:2]==(m,length)])
