"""Interval check for b(s)=s, at t=1, d=0 (k=1, m=0)."""
from itertools import combinations
from math import ceil, factorial, floor
from pathlib import Path
import csv
import mpmath as mp
import numpy as np

def coefficients(order, xs):
    length = max(xs)+order+3
    ans = {}
    for particles, column in [(1,False), (2,False), (1,True)]:
        states = list(combinations(range(length),particles))
        index = {s:k for k,s in enumerate(states)}
        pick = ([(0,)] if column else [(0,),*((x,) for x in xs)]) if particles==1 else [(0,x) for x in xs]
        edges = [np.arange(len(states)) for _ in range(2*particles)]
        mask = np.array([int(0 in s) for s in states], dtype=object)
        for j, state in enumerate(states):
            for h, pos in enumerate(state):
                for v, delta in enumerate((-1,1)):
                    dest = pos + delta
                    if dest<0 or dest>=length or dest in state:
                        continue
                    repl = list(state)
                    repl[h] = dest
                    edges[2*h+v][j] = index[tuple(repl)]
        def twice_exchange(z):
            v = (2*particles)*z
            for e in edges:
                v -= z[e]
            return v
        real = np.ones(len(states),dtype=object)
        if column:
            real *= 0
            real[index[(0,)]] = 1
        imag = np.zeros_like(real)
        prec_real = np.zeros_like(real)
        prec_imag = np.zeros_like(real)
        for n in range(order+1):
            for s in pick:
                ans.setdefault((column,s),[]).append((real[index[s]],imag[index[s]]))
            if n<order:
                next_real = twice_exchange(real) - 4*n*mask*prec_imag
                next_imag = twice_exchange(imag) + 4*n*mask*prec_real
                prec_real,real = real,next_real
                prec_imag,imag = imag,next_imag
    return ans

def main():
    iv=mp.iv
    iv.dps=180
    xs=[16,24,32,40,48,56,64]
    order=185
    coeff=coefficients(order,xs)
    # Exact Taylor coefficients a_n=n!(2i)^n c_n satisfy Gaussian-integer
    # recurrence a_{n+1}=2Kex a_n+4in n_0 a_{n-1}. A Dyson majorant at
    # complex radius 12 bounds every component by exp(4*12+12^2/2).
    # Range of any Taylor walk is <=order; volume chosen accordingly.
    err=iv.exp(120)*iv.mpf(12)**(-order-1)/(1-iv.mpf(1)/12)
    weights=[(-iv.j/2)**n/factorial(n) for n in range(order+1)]
    def total(key):
        out=sum(iv.mpc(int(r),int(i))*w for (r,i),w in zip(coeff[key],weights))
        q=iv.mpf([-1,1])*err
        return out+iv.mpc(q,q)
    u00=total((True,(0,)))
    assert abs(u00)>iv.mpf('0.8')
    rows=[]
    def bounds(z):
        l=floor(float(z.a)*100000)-1
        h=ceil(float(z.b)*100000)+1
        assert iv.mpf(l)/100000<z and z<iv.mpf(h)/100000
        return (l,h)
    for x in xs:
        h=total((False,(0,x)))-total((False,(0,)))*total((False,(x,)))
        leading=3*u00 * iv.j**x*iv.exp(-iv.j)/(2**(x-1)*factorial(x+4))
        rat=h/leading
        rows.append((x,*bounds(rat.real),*bounds(rat.imag),*bounds(abs(rat-1))))
    print('denominator = 100000, |U00(1,0)| > 0.8')
    for row in rows:
        print(row)
    with Path(__file__).with_name('ramp-certified.csv').open('w',newline='') as file:
        w=csv.writer(file)
        w.writerow(('x','Re_lower_num','Re_upper_num','Im_lower_num','Im_upper_num','abs_err_lower_num','abs_err_upper_num'))
        w.writerows(rows)

if __name__=='__main__':
    main()
