"""Validate stored marginals, norms, paired scales, and old profile agreement."""
from analyse import *
from zipfile import ZipFile
sys.path.insert(0,str(D.parents[1]/'第三轮/可积性'))
import profile_test as hist

def histories():
    with ZipFile(hist.SOURCE) as z:
        for name in sorted(z.namelist()):
            if name.startswith('horizon-front/') and name.endswith('_p50.csv.gz'):
                a=hist.read(z,name);b=hist.read(z,name.replace('_p50','_p25'))
                yield b[:,:,0]-b[:,:,1]**2-a[:,:,0]

def recovered_prefix():
    import hashlib
    for name,sha in {
        'N521_D16_s2_p1.csv':'0d730dd09567481b6b0ecad7766ee8f5a375f20dfbf36e092731ecb1c8e1c1dd',
        'N521_D16_s2_p1_diag.csv':'179b011f0efd453e9b45003c2dcdf602150cc7cab11e028c853f17ff3059a905'
    }.items():
        old=(D/'初次运行'/name).read_bytes()
        assert hashlib.sha256(old).hexdigest()==sha
        assert (D/name).read_bytes().startswith(old)
    assert list(read(D/'N521_D16_s2_p1_diag.csv'))[-1]['t']=='600'

def main():
    recovered_prefix()
    spatial=list(read(D/'spatial.csv'))
    windows=list(read(D/'windows.csv'))
    archive=np.stack(list(histories()))
    assert archive.shape==(9,201,101)
    diag=[];old=[];comp=[];tables={}
    for run in labels():
        n=int(run[1:4])
        a,b,v,last=load(run)
        assert last>=300
        for p,x in [(1,b),(2,a)]:
            rows=list(read(D/f'{run}_p{p}_diag.csv'))
            stop=max(t for t,d in x)
            assert [int(r['t']) for r in rows]==list(range(5,stop+1,5))
            assert set(x)=={(t,d) for t in range(5,stop+1,5) for d in range(max(25,math.ceil(2.6*np.sqrt(t)))+1)}
            for (t,d),(y,re,im,e,s) in x.items():
                assert abs(y*(1-y)-re**2-im**2-e*(1-e))<1e-10
                assert abs(entropy(1-2*y)-entropy(1-2*e)-s)<1e-10
            diag.append(dict(run=run,p=p,stop=stop,
                      final_loss=rows[-1]['loss'],sum_sqrt=rows[-1]['sum_sqrt_loss'],
                      max_norm_error=max(abs(float(r['norm_balance'])) for r in rows),
                      max_energy_drift=max(abs(float(r['energy'])-p/4) for r in rows),
                      max_charge_drift=max(abs(float(r['charge'])-n*p/4) for r in rows)))
            assert diag[-1]['max_norm_error']<2e-8
        expected={(t,d,m) for t,d in a if t>=25 for m in range(1,max(9,odd(1.15*np.sqrt(t)))+1,2) if m<=d}
        assert set(v)==expected
        votes={}
        for (t,d,m),p in v.items():
            assert min(p)>-1e-12 and abs(p.sum()-1)<1e-9
            assert abs(p[1]+p[3]-a[t,d][0])<1e-9
            prob=p[0]+p[1]
            assert abs(votes.setdefault((t,m),prob)-prob)<1e-9
        for t in range(100,last+1,5):
            for zone in ('inner','shoulder'):
                r=next(row for row in spatial if row['run']==run and row['zone']==zone and row['rule']=='nine' and int(row['t'])==t)
                ds=slice(int(r['first']),int(r['last'])+1)
                h=archive[:,t//5,ds].mean(axis=1)
                assert np.isfinite(h).all()
                old.append(dict(run=run,zone=zone,t=t,W=r['W'],hist_min=h.min(),hist_max=h.max(),
                                gap_to_range=max(h.min()-float(r['W']),float(r['W'])-h.max(),0)))
        tables[run]={(r['zone'],r['rule'],int(r['t'])):r for r in spatial if r['run']==run}
    ref='N431_D16_s2'
    for run in labels():
        if run==ref:continue
        for zone in ('inner','shoulder'):
            keys=[k for k in tables[run] if k in tables[ref] and k[0]==zone]
            for name in ('MA','Bperp2','W','vote_floor','c','fixed','optimal'):
                v=max(abs(float(tables[run][k][name])-float(tables[ref][k][name])) for k in keys)
                comp.append(dict(reference=ref,other=run,zone=zone,quantity=name,max_diff=v))
    save('diagnostics.csv',diag);save('history.csv',old);save('sensitivity.csv',comp)
    print('checks passed',len(spatial),len(windows),len(old))
if __name__=='__main__':main()
