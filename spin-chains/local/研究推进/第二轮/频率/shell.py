"""Common time law on [R,2R). Strict quadrature and exploratory archived trajectories."""
import csv
import sys
from fractions import Fraction as F
from pathlib import Path

HERE=Path(__file__).resolve().parent
STRICT=HERE/'严格核验'
sys.path.insert(0,str(STRICT))
from gamma_bound import integrate,decimal


def certified(cases):
    data={d:[] for d in range(5,27)}
    with (STRICT/'nodes.csv').open() as f:
        for row in csv.DictReader(f):
            d=int(row['d'])
            if d in data:
                assert F(row['t'])==F(len(data[d]),2)
                data[d].append(F(row['W_lower']))
    assert all(len(x)==271 for x in data.values())
    out=[]
    for R in range(5,14):
        mean=[sum(row)/R for row in zip(*(data[d] for d in range(R,2*R)))]
        for c,k in cases:
            order,trap,edge,rem,tail,lower=integrate(mean,k/(c*R*R),k)
            out.append([R,c,k,order,decimal(trap),decimal(edge,True),decimal(rem,True),
                        decimal(tail,True),decimal(lower)])
    return out


def save(name,fields,rows):
    with (HERE/name).open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(fields.split())
        writer.writerows(rows)


def scout(cases):
    import numpy as np
    from scipy.special import gammaincc
    from zipfile import ZipFile
    from remote import groups,SOURCE
    with ZipFile(SOURCE) as z:
        w=np.stack([np.nan_to_num(x,nan=-1) for _,x in groups(z)])
    assert w.shape==(9,201,66)
    cells=np.minimum(w[:,:-1],w[:,1:])
    out=[]
    for R in range(14,34):
        mean=cells[:,:,R:2*R].mean(axis=2)
        for c,k in cases:
            mass=-np.diff(gammaincc(k,np.arange(201)*5*float(k/(c*R*R))))
            values=(mean+1)@mass-1
            out.append([R,c,k,min(values),max(values)])
    return out


if __name__=='__main__':
    cases=[(F(c,10),k) for c in range(5,11) for k in (1,2,4,8,16)]
    save('shell_cert.csv','R c k order trap_lower edge_upper remainder_upper tail_upper lower',certified(cases))
    if '--strict' not in sys.argv:
        save('shell_scout.csv','R c k worst best',scout(cases))
