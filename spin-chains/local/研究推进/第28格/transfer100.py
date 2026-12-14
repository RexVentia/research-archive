"""Transfer the improved 100 radius to the exact archived tensor reference."""
import csv
import hashlib
import sys
from fractions import Fraction as F
from functools import cache

from forward28 import HERE, WORK
from improve50 import STEPS, STORE, getrow, single_thread, start_ledger
from rounding28 import check_gate, gamma


def squared_distance(a,b):
    import numpy as np
    assert len(a)==len(b)==114
    for state in (a,b):
        assert state[0].shape[0]==state[-1].shape[-1]==1
        assert np.linalg.norm(state[0]) < 1.01
        for site in state[1:]:
            l,s,r=site.shape
            assert s==2 and max(l,r)<=112
            w=site.reshape(l,2*r)
            assert np.linalg.norm(w@w.conj().T-np.eye(l))<3e-12
    # Right-to-left overlap of the polar-repaired chains. See the proof in the note.
    gram=F('3.1e-12')+4*gamma(8*224)*113
    delta=F('5e-11')
    assert gram<2*delta-delta**2 and 112+11*gram<113
    gemm=4*gamma(8*112)*11*11
    per_site=(2*delta+delta**2)*F('1.001')+4*gemm*F('1.001')+F('1e-14')
    assert per_site<F('3.2e-10')
    assert 2*(113*per_site*F('1.011')**2+F('2e-10'))+F('1e-11') < F('8e-8')
    x=np.ones((1,1),dtype=np.complex128)
    for j in range(113,-1,-1):
        x=sum(a[j][:,s,:]@x@b[j][:,s,:].conj().T for s in range(2))
    aa=float(np.vdot(a[0],a[0]).real)
    bb=float(np.vdot(b[0],b[0]).real)
    ab=float(abs(x[0,0]))
    raw=F(aa)+F(bb)-2*F(ab)
    return raw,raw+F('8e-8')


def transfer(p):
    single_thread()
    import numpy as np
    error,boundary,split,_=start_ledger(p)
    import prefix as old
    with (HERE/f'edge_saving_{p}.csv').open() as f:
        edge=next(r for r in csv.DictReader(f) if int(r['steps'])==STEPS)
    assert F(edge['old_split_upper'])-F('1e-10') <= split <= F(edge['old_split_upper'])
    edge_saving=F(edge['saving_lower'])
    assert 0<edge_saving<split
    split-=edge_saving
    prior_path=old.PRIOR/'new-prefix/regenerate'/f'checkpoint_{p}_100.npz'
    file=STORE/f'improve50_{p}.npz'
    with np.load(file) as z:
        stop,inc,disc=map(int,z['bookkeeping'])
        assert stop==100*STEPS
        a=[z[f'site_{i}'] for i in range(114)]
    row=getrow(HERE/f'improve50_{p}.csv',100)
    assert F(inc,10**13)==F(row['range_error']) and F(disc,10**13)==F(row['discard_error'])
    with np.load(prior_path) as z:
        b=[z[f'arr_{i}'] for i in range(114)]
    raw,d2=squared_distance(a,b)
    distance=old.sqrtb(d2)[1]
    check_gate(150,13,F('8.3e-11'),F('5e-10'))
    projected=F(inc,10**13)-50*STEPS*2*113*F('2.499e-9')
    assert projected>0
    radius=error+split+projected+F(disc,10**13)+F('2e-6')
    transferred=radius+distance
    prior,kind,_,_=old.choose(p,F(100),28)
    assert kind=='mid' and transferred<prior
    with file.open('rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
    file.with_suffix('.sha256').write_text(f'{digest}  {file.name}\n',encoding='ascii')
    result={'pnum':p,'start_50_upper':old.decimal(old.up(error)),
            'included_72_tail_upper':old.decimal(old.up(boundary)),
            'edge_saving_lower':edge['saving_lower'], 'split_upper':old.decimal(old.up(split)),
            'range_upper':old.decimal(old.up(projected)),
            'discard_upper':old.decimal(old.up(F(disc,10**13))), 'segment_pad':'0.000002',
            'new_center_radius_upper':old.decimal(old.up(radius)),
            'squared_distance_raw':str(raw),'squared_distance_pad':'0.00000008',
            'distance_upper':old.decimal(old.up(distance)),
            'transferred_upper':old.decimal(old.up(transferred)),
            'prior_upper':old.decimal(old.up(prior)),
            'saving_lower':old.decimal(old.down(prior-transferred))}
    with (HERE/f'transfer100_{p}.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(result))
        writer.writeheader()
        writer.writerow(result)
    print(result,flush=True)


@cache
def transferred_radius(p):
    with (HERE/f'transfer100_{p}.csv').open() as f:
        row=next(csv.DictReader(f))
    assert int(row['pnum'])==p
    return F(row['transferred_upper'])


if __name__=='__main__':
    for p in sys.argv[1:] or ('2','1'):
        transfer(int(p))
