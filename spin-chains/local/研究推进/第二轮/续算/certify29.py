"""Trace the finite-state error and read the rooted fidelity cap for late XXX sites."""
import argparse
import csv
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as F

sys.dont_write_bytecode=True
from evolve29 import HERE,OLD,WORK
from improve50 import single_thread,getrow
single_thread()
sys.path.insert(0,str(WORK/'continuation'))
import numpy as np
import prefix as old
from retime import moments
from edge_population import split_bound
from dress_certificate import rotated_center
from dress_readout import readout
from rounding28 import check_gate
from spherical28 import bound
sys.path.insert(0,str(HERE.parent/'半径'))
from radius_credit import credit135,extra_credit

spec=importlib.util.spec_from_file_location('echo29',HERE.parent/'回波'/'volume.py')
echo=importlib.util.module_from_spec(spec)
spec.loader.exec_module(echo)


def upper(x):
    return old.decimal(old.up(x))


def lower(x):
    return old.decimal(old.down(x))


def root(x):
    return old.sqrtb(x)[1]


def load(p,name='high'):
    with (HERE/f'{name}_{p}.csv').open() as f:
        return {F(r['t']):r for r in csv.DictReader(f) if r.get('rank')}


def ledger(p,t,rows):
    assert t>135 and (4*t).denominator==1
    label='A' if p==2 else 'B'
    inherited=F(getrow(OLD/'highrank_bridge.csv',135)[f'{label}_high_radius'])
    steps=int(rows[t]['steps'])
    assert steps%4==0 and steps>=20 and int(rows[t]['rank'])<=150
    check_gate(150,13,F('8.3e-11'),F('5e-10'))
    mean,second=moments(F(p,4))
    sigma_lo,sigma_hi=old.sqrtb(second-mean**2)
    static=F(3415,1000)*F(p,4)
    def numerical(x):
        r=rows[x]
        assert int(r['steps'])==steps and int(r['rank'])<=150
        projected=F(r['range_error'])-(x-135)*steps*226*F('2.499e-9')
        assert projected>=0
        return projected,F(r['discard_error']),F('2e-6')
    q=[]
    for i in range(int(4*(t-135))+1):
        x=135+F(i,4)
        coarse=split_bound(steps,(x-135)*(sigma_hi+root(F(9,8)*static)),x-135)
        radius=inherited+sum(numerical(x))+coarse
        assert radius<F(1,10)
        measured=F(rows[x]['y0'])+F(rows[x]['y1'])+F('2e-6')
        q.append(min(static,(root(measured)+root(F(2))*radius)**2,measured+2*radius))
    caps=[min(static,max(a,b)+F(3,256)) for a,b in zip(q,q[1:])]
    cubic=sum(sigma_hi+root(F(9,8)*x) for x in caps)/4
    split=split_bound(steps,cubic,t-135)
    projected,discard,pad=numerical(t)
    assert max(F(rows[t][k]) for k in ('range_error','discard_error'))<F('.09')
    # The stored base was rounded once after summing. Leave a grid unit when
    # using a discount proved with the separately rounded transfer distance.
    credit=credit135(p)-F('1e-10')+extra_credit((t-135)*steps)
    ordinary=inherited+projected+discard+pad+split-credit
    alpha=F(50,24*36**2)+F(35,24*32**2)+(t-135)/(24*steps**2)
    saving=sigma_lo*(alpha-3*alpha*alpha/4)
    assert 0<alpha<F(1,200) and 0<saving<ordinary<F(1,10)
    return dict(inherited=inherited,projected=projected,discard=discard,pad=pad,
                split=split,credit=credit,ordinary=ordinary,alpha=alpha,saving=saving,rotated=ordinary-saving,
                q_max=max(caps))


def certify(p,t,sites,name):
    rows=load(p,name)
    budget=ledger(p,t,rows)
    raw=rows[t]
    path=HERE/f'{name}_{p}_{float(t):g}.npz'
    with path.open('rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
    stamp=path.with_suffix('.sha256')
    if stamp.exists():
        assert stamp.read_text(encoding='ascii').split()[0]==digest
    else:
        stamp.write_text(f'{digest}  {path.name}\n',encoding='ascii')
    with np.load(path) as z:
        assert len(z.files)==115
        i,inc,disc=map(int,z['bookkeeping'])
        assert i==int(raw['steps'])*t and F(inc,10**13)==F(raw['range_error'])
        assert F(disc,10**13)==F(raw['discard_error'])
        state={f'site_{j}':z[f'site_{j}'] for j in range(114)}
        bond=1
        for site in state.values():
            assert site.shape[:2]==(bond,2) and site.dtype==np.complex128 and np.isfinite(site).all()
            bond=site.shape[2]
            assert 0<bond<=int(raw['rank'])
        assert bond==1
    result={}
    for d in sites:
        info=readout(state,d)
        assert abs(info['Z'][0]-(1-2*F(raw[f'y{d}'])))<F('2e-6')
        assert abs(root(info['X'][0]**2+info['Y'][0]**2)-2*F(raw[f'u{d}']))<F('2e-6')
        center,cost=rotated_center(info,d,budget['alpha'])
        radius=budget['rotated']+cost
        finite=bound(center,radius,p==2,d)
        opposite=bound(center,radius,p!=2,d)
        volume=min(old.cf.volume(114,d,t,p,b=b) for b in (6,7,8))
        pad=old.cf.entropy_padding(center,p,d,radius,volume)
        spans=(12,)*6+(11,) if d==29 else (12,)*5+(11,)*2
        new_volume=echo.volume(t,p,d,spans=spans)
        new_pad=old.cf.entropy_padding(center,p,d,radius,new_volume)
        result[d]=dict(t=str(t),d=d,pnum=p,sha256=digest,steps=raw['steps'],rank=raw['rank'],
                       **{k:(lower(v) if k in ('saving','credit') else str(v) if k=='alpha' else upper(v)) for k,v in budget.items()},
                       readout={axis:list(map(str,values)) for axis,values in info.items()},
                       center=center,center_cost=upper(cost),radius=upper(radius),
                       finite_bound=upper(finite) if p==2 else lower(finite),
                       opposite_bound=lower(opposite) if p==2 else upper(opposite),
                       legacy_volume=upper(volume),legacy_pad=upper(pad),
                       echo_spans=list(spans),echo_volume=upper(new_volume),echo_pad=upper(new_pad))
    target=HERE/f'{name}_budget_{p}_{float(t):g}.json'
    target.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('t',type=F)
    parser.add_argument('--name',default='high')
    parser.add_argument('--sites',nargs='+',type=int,default=[29,30],choices=[29,30])
    args=parser.parse_args()
    a,b=[certify(p,args.t,args.sites,args.name) for p in (2,1)]
    target=HERE/f'{args.name}_bounds_{float(args.t):g}.csv'
    with target.open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['t','d','A_radius','B_radius','A_finite_upper','B_finite_lower','finite_G_upper',
                         'A_legacy_volume','B_legacy_volume','A_legacy_pad','B_legacy_pad','legacy_G_upper',
                         'A_echo_volume','B_echo_volume','A_echo_pad','B_echo_pad','echo_G_upper','echo_G_lower'])
        for d in args.sites:
            hi=F(a[d]['finite_bound'])-F(b[d]['finite_bound'])
            legacy=hi+F(a[d]['legacy_pad'])+F(b[d]['legacy_pad'])
            new=hi+F(a[d]['echo_pad'])+F(b[d]['echo_pad'])
            lo=F(a[d]['opposite_bound'])-F(b[d]['opposite_bound'])-F(a[d]['echo_pad'])-F(b[d]['echo_pad'])
            record=[str(args.t),d,a[d]['radius'],b[d]['radius'],a[d]['finite_bound'],b[d]['finite_bound'],
                    upper(hi),a[d]['legacy_volume'],b[d]['legacy_volume'],a[d]['legacy_pad'],b[d]['legacy_pad'],upper(legacy),
                    a[d]['echo_volume'],b[d]['echo_volume'],a[d]['echo_pad'],b[d]['echo_pad'],upper(new),lower(lo)]
            writer.writerow(record)
            print(*record,flush=True)
    rows=[]
    for table in HERE.glob(f'{args.name}_bounds_*.csv'):
        with table.open() as f:
            rows.extend(csv.DictReader(f))
    with (HERE/f'{args.name}_summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(sorted(rows,key=lambda r:(int(r['d']),F(r['t']))))


if __name__=='__main__':
    main()
