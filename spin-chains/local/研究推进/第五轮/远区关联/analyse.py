"""Aggregate actual paired trajectories. All numeric signal tests are exploratory."""
from forward import D,odd,np,csv,math
from scipy.special import entr
from pathlib import Path
import sys
from collections import defaultdict

def read(f):
    with f.open() as h:
        yield from csv.DictReader(h)

def save(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader();w.writerows(rows)

def labels():
    return [f.name.removesuffix('_p2_votes.csv') for f in sorted(D.glob('*_p2_votes.csv'))]

def load(run):
    a,b=[{(int(r['t']),int(r['d'])):np.array([float(r[k]) for k in ['y','cre','cim','small','asym']]) for r in read(D/f'{run}_p{p}.csv')} for p in (2,1)]
    votes={(int(r['t']),int(r['d']),int(r['m'])):np.array([float(r[k]) for k in ['pp','pn','np','nn']]) for r in read(D/f'{run}_p2_votes.csv')}
    tmax=min(max(x[0] for x in k) for k in (a,b,votes))
    return a,b,votes,tmax

def entropy(b):
    return entr((1+b)/2)+entr((1-b)/2)

def stats(a,b,p):
    # rows of p correspond to different target sites or times
    ma=4*a[:,3]*(1-a[:,3])
    bx=2*b[:,1];by=-2*b[:,2]
    y=bx**2+by**2
    det=4*(np.sqrt(np.maximum(0,p[:,0]*p[:,3]))-np.sqrt(np.maximum(0,p[:,1]*p[:,2])))**2
    assert np.max(det-ma)<1e-7
    assert np.max(abs(p[:,1]+p[:,3]-a[:,0]))<1e-7
    c=-p[:,0]+p[:,1]+p[:,2]-p[:,3]
    z=(4*bx-by)/np.sqrt(17)
    return np.column_stack([ma,y,ma+y-1,a[:,4]-b[:,4],det,det+y-1,c,z,bx,by,p])

def average(data,weights=None):
    ma,y,w,g,det,dw,c,z,bx,by,*p=np.average(data,axis=0,weights=weights)
    b=np.hypot(bx,by)
    cond=sum(entr(p))-sum(entr(np.array(p).reshape(2,2).sum(axis=1)))
    u=.55*c-np.log(2*np.cosh(.55)*np.cosh(1.8))
    return dict(MA=ma,Bperp2=y,W=w,G=g,vote_floor=det,vote_W=dw,c=c,b_fixed=z,b_best=b,
                B_angle_deg=np.degrees(np.arctan2(by,bx)),fixed=u+1.8*z,rotated=u+1.8*b,
                optimal=np.log(2)-entropy(b)-cond)

zones={'inner':(1.2,1.6),'shoulder':(1.6,1.85),'outer':(2.25,2.6)}
rules={'nine':None,'x04':.4,'x06':.6,'x08':.8,'x10':1.0}

def piece(run,a,b,v,last):
    rows=[]
    for t in range(100,last+1,5):
        for zone,(lo,hi) in zones.items():
            ds=[d for d in range(80) if lo<=(d+.5)/np.sqrt(t)<hi or (zone=='inner' and (d+.5)/np.sqrt(t)==hi)]
            if zone=='shoulder':ds=[d for d in ds if (d+.5)/np.sqrt(t)>lo]
            al,bl=[np.array([x[t,d] for d in ds]) for x in (a,b)]
            for rule,h in rules.items():
                m=9 if h is None else odd(h*np.sqrt(t))
                p=np.array([v[t,d,m] for d in ds])
                rows.append(dict(run=run,t=t,zone=zone,first=ds[0],last=ds[-1],rule=rule,m=m,**average(stats(al,bl,p))))
    return rows

def remote(run,a,b,v,last):
    # Same sinc^8 kernel as round 4, now at d-dependent time and bandwidth.
    rows=[]
    for d in range(27,43):
        t0=196*(d/24)**2
        width=.18*(24/d)**2
        assert 8*width<2*np.pi/5
        for rule,scale in rules.items():
            m=9 if scale is None else odd(scale*np.sqrt(t0))
            ts=[t for t in range(25,last+1,5) if (t,d,m) in v]
            if not ts or t0>last:continue
            k=5*width*np.sinc(width*(np.array(ts)-t0)/np.pi)**8/(151*np.pi/315)
            mass=k.sum()
            assert mass<1+1e-12
            data=stats(*[np.array([x[t,d] for t in ts]) for x in (a,b)],np.array([v[t,d,m] for t in ts]))
            out=average(data,k)
            worst=-.55-1.8-np.log(2*np.cosh(.55)*np.cosh(1.8))
            rows.append(dict(run=run,d=d,t0=t0,rule=rule,m=m,mass=mass,
                             fixed_padded=mass*out['fixed']+(1-mass)*worst,
                             rotated_padded=mass*out['rotated']+(1-mass)*worst,**out))
    return rows

def main():
    pieces=[];windows=[];stops={}
    for run in labels():
        a,b,v,last=load(run)
        stops[run]=last
        pieces.extend(piece(run,a,b,v,last))
        windows.extend(remote(run,a,b,v,last))
    save('spatial.csv',pieces)
    if windows:save('windows.csv',windows)
    for run,last in stops.items():
        print(run,last)
        for r in pieces:
            if r['run']==run and r['zone']!='outer' and r['t']==last and r['rule'] in ('nine','x06','x10'):
                print(r['zone'],r['rule'],*(round(r[k],4) for k in ['MA','Bperp2','vote_floor','vote_W','c','b_fixed','B_angle_deg','fixed','rotated','optimal']))
if __name__=='__main__':main()
