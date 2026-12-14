"""Diagnostic estimates from archived *floating-point* TEBD runs, with no new sign assertion."""
from pathlib import Path
import csv
from math import sqrt, asin
import sys

def read(path, s, distance=15):
    data = {}
    t0, w0, error = 0., 0., 0.
    with path.open() as source:
        for row in csv.DictReader(source):
            if int(row['d']) != distance:
                continue
            t = float(row['theta'])
            w = float(row['accumulated_discarded_weight'])
            nsweeps = round(2*s*(t-t0))
            assert w >= w0 and nsweeps > 0
            error += sqrt(nsweeps*(w-w0))
            data[t] = float(row['asymmetry']), error
            t0,w0 = t,w
    return data

if __name__ == '__main__':
    base = (Path(sys.argv[1]) if len(sys.argv)>1 else
            Path(__file__).resolve().parents[2]/'old-cert'/'retry-numerics')
    print('N,S,distance,theta,gap,SVD_A,SVD_B,gap_plus_SVD_estimate')
    for n, s in ((144,12),(260,8)):
        for d in (15,16):
            a,b = (read(base/f'N{n}_D24_step{s}_p{p}.csv',s,d) for p in (50,25))
            for t in (41., 44.5, 47.5, 48., 50., 54., 55., 55.5, 60.,64.):
                if t not in a or t not in b:
                    continue
                ca,ea = a[t]; cb,eb = b[t]
                print(f'{n},{s},{d},{t},{ca-cb:.9f},{ea:.9f},{eb:.9f},'
                      f'{ca-cb+1.4*(asin(ea)+asin(eb)):.9f}')
