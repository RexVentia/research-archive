"""Independent finite-difference checks for the one-magnon formulas in the note."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import jv
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

def laplacian(n):
    diagonal = np.ones(n)
    diagonal[[0,-1]] = .5
    hops = np.full(n-1,-.5)
    return diags([hops,diagonal,hops],[-1,0,1]).tocsr()

r=1-np.sqrt(2.)
E=1+np.sqrt(2.)
rad=900
grid=np.arange(-rad,rad+1)
D=np.zeros(len(grid));D[rad]=1.
line=laplacian(len(grid))+diags(D)
b=2**(-.25)*r**abs(grid)
h=laplacian(rad+1);D=np.zeros(rad+1);D[0]=1.
half=h+diags(D)
hole=h+diags(np.ones(rad+1)-D)
b_hole=np.sqrt(8.)/3*(1/3.)**np.arange(rad+1)
print('particle norm/residual',np.linalg.norm(b),np.linalg.norm(line@b-E*b))
print('hole norm/residual',np.linalg.norm(b_hole),np.linalg.norm(hole@b_hole-b_hole/3))
with (Path(__file__).parent/'linear_response.csv').open('w',newline='') as out:
    rows=csv.writer(out)
    rows.writerow(['t','d','half_exact_real','half_exact_imag','half_error','bulk_residual_after_atom'])
    for t in (10.,40.,160.,640.):
        ph=np.exp(-1j*t)
        half_profile=expm_multiply((-1j*t)*half,np.ones(rad+1))
        full_profile=expm_multiply((-1j*t)*line,np.ones(2*rad+1))
        for d in (0,1,2,5):
            exact=ph*(jv(0,t)+2*sum((1j)**n*jv(n,t) for n in range(1,d+1)))
            atom=(1-1/np.sqrt(2.))*r**d*np.exp(-1j*E*t)
            rows.writerow([t,d,exact.real,exact.imag,abs(half_profile[d]-exact),abs(full_profile[rad+d]-atom)])
            if d==0: print('t, half err, full remainder',t,abs(half_profile[d]-exact),abs(full_profile[rad+d]-atom))
