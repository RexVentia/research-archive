"""Evaluate all one-site shell witnesses in cached MPS snapshots."""
from latecheck import start,read,radius,localcut,folder,base,F,outward,energy_strang,charge_constant
from bell_sites import mixed_coord,arc_interval,clip
from decide import sqrtb
import csv,numpy as np,sys
def extract(path,ds):
    saved=np.load(path)
    env=np.ones((1,1));row={}
    for j in range(max(ds)+1):
        a=saved[f'arr_{j}']
        u,v=a[:,0,:],a[:,1,:];left,right=env@u,env@v
        if j in ds:
            norm=(np.vdot(u,left)+np.vdot(v,right)).real
            assert .9<norm<1.1
            row[f'y{j}']=str(np.vdot(v,right).real/norm)
            row[f'u{j}']=str(abs(np.vdot(v,left))/norm)
        env=u.conj().T@left+v.conj().T@right
    return row
def shell(t):
    return [j for j in range(50) if 4*t<=(2*j+1)**2<=16*t]
def parent_time(t):return F(t,4)
def parent_table(t,ds):
    from check import radius as rad
    table={}
    for p in (2,1):
        with (base/'next-shell'/f'run_{p}_72_144_36.csv').open() as f:
            rr=next(z for z in csv.DictReader(f) if F(z['t'])==t)
        rr['p']=F(p,4);table[p]=(rr,rad(rr,72,144))
    return table
def calc(table,d,cut,dt=F(0)):
    a,ea=table[2];b,eb=table[1];ea+=dt/2;eb+=dt*sqrtb(F(3,16))[1]
    al,ah=mixed_coord(a,d,ea)
    u=2*F(b[f'u{d}']);e=F(2,10**6)
    bl,bh=arc_interval(clip(u-e),clip(u+e),eb)
    # one-site volume trace changes determinant by at most T, |rho01|^2 also ≤ T.
    return (al*al+bl*bl-1)/4-2*cut,(ah*ah+bh*bh-1)/4+2*cut
def execute(t,dt=F(0)):
    big=shell(t);small=shell(parent_time(t))
    rs={}
    for p in (2,1):
        path=(base/'continuation' if t<=100 else folder)/f'checkpoint_{p}_{t}.npz'
        if t<=100:
            from continue_witness import errors
            _,ee=errors(p,F(t),local=True);e=sum(ee)+F(1,10**12)
        else:e=radius(read(p)[F(t)],F(t),p)
        rawfile=folder/f'shell_nodes_{p}_{t}.csv'
        if path.exists():
            row=extract(path,big)
            with rawfile.open('w') as fh:
                w=csv.writer(fh);w.writerow(('d','y','u'));w.writerows((d,row[f'y{d}'],row[f'u{d}']) for d in big)
        else:
            with rawfile.open() as fh:
                row={f'{key}{z["d"]}':z[key] for z in csv.DictReader(fh) for key in ('y','u')}
        rs[p]=(row,e)
    ps=parent_table(parent_time(t),small)
    cut=localcut(t+dt,max(big))
    out=folder/f'shell_{t}.csv'
    with out.open('w') as f:
        w=csv.writer(f);w.writerow(('time','halfwidth','d','m_lo','m_hi','parent','parent_lo','parent_hi','gain_lo'))
        for d in big:
            j=min(max(d//2,min(small)),max(small));lo,hi=calc(rs,d,cut,dt);a,b=calc(ps,j,F(0));r=(t,dt,d,outward(lo,False),outward(hi,True),j,outward(a,False),outward(b,True),outward(lo-b,False));w.writerow(r)
            print(*r,sep=',')
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):execute(t)
