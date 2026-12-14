"""Compare asymptotic block retentions with the independent mirror/image propagator."""
import csv
from pathlib import Path
import mpmath as mp

mp.mp.dps = 60
i = mp.j
DIREC = Path(__file__).resolve().parent

# Entries are unnormalized sine coefficients, slowest vanishing index r,
# and the coefficients of k^(2r+1) at the two band edges.
cases = [
    ("end_site", [1], 0, 1, 1),
    ("three_sites", [3, 0, -1], 1, 4, 4),
    ("five_sites", [10, 0, -5, 0, 1], 2, 16, 16),
    # 8 sin^3(k) [1 + i cos(k)]
    ("complex_two_edges", [6, 2j, -2, -1j], 1, 8*(1+1j), 8*(1-1j)),
    # 8 sin^3(k) [1 - cos(k)]; the k=0 edge vanishes to fifth order.
    ("unequal_edges", [6, -2, -2, 1], 1, 0, 16),
]

def hermite_modulus_coefficients(r):
    # H_r polynomial coefficients, ascending powers of v.
    coeffs = [mp.mpc(1)]
    for s in range(r):
        result = [mp.mpc(0)] * (s + 2)
        for p, coefficient in enumerate(coeffs):
            result[p + 1] += coefficient
            result[p] -= i * (2*s + 3 + 2*p) * coefficient
        coeffs = result
    return [mp.re(sum(coeffs[j] * mp.conj(coeffs[2*a-j])
                      for j in range(max(0, 2*a-r), min(r, 2*a)+1))) for a in range(r+1)]

def reference(ell, z, weights):
    nmax = ell + max(weights)
    b = [mp.besselj(0, z), mp.besselj(1, z)]
    for j in range(1, nmax):
        b.append((2*j/z)*b[-1] - b[-2])
    def bj(n):
        return b[n] if n >= 0 else (-1)**(-n)*b[-n]
    return sum(abs(sum(c * (i**((j-m) % 4)) * (bj(j-m)-((-1)**m)*bj(j+m))
                       for m, c in weights.items()))**2 for j in range(1, ell+1))

def generate():
    rows = []
    for label, ws, r, c1, c2 in cases:
        ws = list(map(mp.mpc, ws))
        norm = mp.sqrt(sum(abs(w)**2 for w in ws))
        wdict = {k: w/norm for k,w in enumerate(ws, 1) if w}
        cc = (abs(mp.mpc(c1))**2 + abs(mp.mpc(c2))**2)/(2*norm**2)
        coefs=hermite_modulus_coefficients(r)
        for ell in (32, 128, 512, 1024):
            for beta in (mp.mpf('1.5'), mp.mpf('2.0'), mp.mpf('2.5')):
                z = mp.power(ell, beta)
                approx = 4*cc/mp.pi * sum(h * mp.mpf(ell)**(4*a+3) /
                            ((4*a+3)*z**(2*r+2*a+3)) for a,h in enumerate(coefs))
                val = reference(ell,z,wdict)
                rows.append([label, r,ell,str(beta),mp.nstr(z,18),mp.nstr(val,20),
                             mp.nstr(approx,20),mp.nstr(val/approx-1,10)])
    with (DIREC/'uniform_limit_checks.csv').open('w', newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['packet','r','ell','beta','z_2theta_ell_to_beta','mirror_exact_60dps','leading_formula','relative_difference'])
        writer.writerows(rows)
    for label, *_ in cases:
        rows_case=[r for r in rows if r[0]==label]
        print(label,[(ell,round(max(abs(float(r[-1])) for r in rows_case if r[2]==ell),7)) for ell in (32,128,512,1024)])
if __name__=='__main__':
    generate()
