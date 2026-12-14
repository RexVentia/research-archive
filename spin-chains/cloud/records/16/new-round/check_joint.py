"""Independent lattice check along t=sqrt(x)/2. All Taylor coefficients are exact integers."""
import csv
from pathlib import Path
import sys
import mpmath as mp
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here / 'purity'))
from verify_tail import work

mp.mp.dps = 240
xs = [16, 36, 64, 100]
times = [2, 3, 4, 5]
rows = work(xs, [0], times, order=275)
out = []
for t, d, x, re, im, _ in rows:
    if x != (2*t)**2:
        continue
    f = mp.factorial(x-1)*(mp.mpf(2)/t)**(x-1)*mp.besselj(x-1,t)
    ratio = mp.mpc(re,im)/f
    scale = (mp.mpf(t)**(x+2)/(2**(x-1)*mp.factorial(x+2))
             *abs(mp.besselj(0,t)-1j*mp.besselj(1,t))*f)
    # K_1,K_2 have absolute row-sum norm <= 3,5. Bound tails of
    # f2 and of the product of two truncated f1 series independently.
    a = lambda k: mp.exp(k*t)*(k*t)**276/mp.factorial(276)
    tail = (a(5)+2*mp.exp(3*t)*a(3)+a(3)**2)/scale
    assert tail < mp.mpf('1e-22')
    out.append([x,t,float(f),float(ratio.real),float(ratio.imag),
                float(abs(ratio-1)),float(tail)])
with (here/'joint-check.csv').open('w',newline='') as stream:
    w=csv.writer(stream)
    w.writerow(['x','t','F_xminus1','ratio_real','ratio_imag','absolute_relative_deviation',
                'analytic_Taylor_tail_over_main'])
    w.writerows(out)
print(out)
