"""Analyse the finite N=151 product runs. No claim of numerical enclosure."""
from evolve import HERE,np,csv,math
from fractions import Fraction as F
from scipy.special import entr
import gzip,io
from zipfile import ZipFile

def read(p,rank,s):
    path=HERE/f'N151_D{rank}_s{s}_p{p}.csv'
    dat=np.loadtxt(path,delimiter=',',skiprows=1).reshape(361,81,8)
    assert np.all(dat[:,:,0]==np.arange(361)[:,None]/2) and np.all(dat[:,:,1]==np.arange(81))
    y,u,e,c=dat[:,:,2],np.hypot(dat[:,:,3],dat[:,:,4]),dat[:,:,5],dat[:,:,6]
    return np.stack([y,u,e,c],axis=-1)

def ext(p):
    rows=[]
    with (HERE/f'extend_{p}.csv').open() as f:
        for i,r in enumerate(csv.DictReader(f)):
            assert F(r['t'])==100+F(i,4)
            if i>320:break
            if i%2:continue
            y=np.array([float(r[f'y{j}']) for j in range(39)])
            u=np.array([float(r[f'u{j}']) for j in range(39)])
            e=(1-np.sqrt((1-2*y)**2+4*u*u))/2
            c=entr(y)+entr(1-y)-entr(e)-entr(1-e)
            rows.append(np.stack([y,u,e,c],axis=-1))
    return np.array(rows)

def signal(a,b):
    g=a[...,3]-b[...,3]
    w=4*b[...,1]**2-(1-2*a[...,0])**2-4*a[...,1]**2
    assert np.max(abs(w-(4*b[...,1]**2+4*a[...,2]*(1-a[...,2])-1)))<1e-12
    return g,w

def save(name,header,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)

def distance(x,y):
    # Euclidean half-chord of extended unit vectors equals purified
    # distance of the two qubits after optimal independent phase alignment.
    def ext(x):
        y,u,e=x[...,0],x[...,1],x[...,2]
        return np.stack((1-2*y,2*u,2*np.sqrt(e*(1-e))),axis=-1)
    return np.linalg.norm(ext(x)-ext(y),axis=-1)/2

def shells(tag,w):
    rows=[]
    for r in range(5,31):
        a,b=2.3,2.7
        x=np.arange(len(w))*.5/r**2
        surv=(b*np.exp(-a*x)-a*np.exp(-b*x))/(b-a)
        weights=-np.diff(surv)
        avg=w[:,r:2*r].mean(axis=1)
        low=weights@np.minimum(avg[:-1],avg[1:])
        middle=weights@((avg[:-1]+avg[1:])/2)
        high=weights@np.maximum(avg[:-1],avg[1:])
        rows.append([tag,r,low,middle,high,surv[-1],low-surv[-1],high+surv[-1],(low-surv[-1])*(b-a)/(a*b)])
    return rows

def historical():
    records={}
    with ZipFile(HERE.parents[2]/'资料库原件/Arrival_and_Order_Evidence.zip') as z:
        for name in z.namelist():
            if not name.startswith('horizon-front/') or not name.endswith(('_p25.csv.gz','_p50.csv.gz')):continue
            with z.open(name) as raw,gzip.open(raw,'rt',encoding='utf8') as f:
                for row in csv.DictReader(f):
                    t,d=int(row['theta']),int(row['d'])
                    if t!=180 or d not in (29,30):continue
                    y,e=float(row['occupation']),float(row['small_eigenvalue'])
                    u=math.sqrt(y*(1-y)-e*(1-e))
                    c=entr(y)+entr(1-y)-entr(e)-entr(1-e)
                    tag=name.rsplit('/',1)[1].rsplit('_p',1)[0]
                    records[tag,d,2 if name.endswith('_p50.csv.gz') else 1]=np.array([y,u,e,c])
    assert len(records)==36
    return records

def run(full):
    runs={'D32s4':(read(2,32,4),read(1,32,4))}
    if full:
        runs['D48s8']=(read(2,48,8),read(1,48,8))
    rows,ends,comparisons,hist=[],[],[],[]
    for tag,(a,b) in runs.items():
        rows.extend(shells(tag,signal(a,b)[1]))
    save('frequency.csv','run R sampled_min sampled_mid sampled_max tail pessimistic optimistic raw_pessimistic',rows)
    if full:
        a,b=ext(2),ext(1)
        n=min(len(a),len(b))
        runs['extended']=(a[:n],b[:n])
    refa,refb=runs['D48s8' if full else 'D32s4']
    rg,rw=signal(refa,refb)
    for tag,(a,b) in runs.items():
        g,w=signal(a,b)
        offset=200 if tag=='extended' else 0
        for d in range(min(39,g.shape[1])):
            for t in (135,138,150,160,170,180):
                i=2*t-offset
                if i>=len(a):continue
                ends.append([tag,d,t,g[i,d],w[i,d],*a[i,d],*b[i,d]])
            idx=slice(offset,offset+len(g))
            comparisons.append([tag,d,offset/2,(offset+len(g)-1)/2,np.max(abs(g[:,d]-rg[idx,d])),
                np.max(abs(w[:,d]-rw[idx,d])),np.max(distance(a[:,d],refa[idx,d])),np.max(distance(b[:,d],refb[idx,d]))])
    save('readings.csv','run d t G W yA uA eA CA yB uB eB CB',ends)
    save('comparison.csv','run d begin end max_abs_G max_abs_W max_PD_A max_PD_B',comparisons)
    archive=historical()
    for tag,d,p in sorted(archive):
        if p!=2:continue
        a,b=archive[tag,d,2],archive[tag,d,1]
        hist.append([tag,d,*signal(a,b),distance(a,refa[-1,d]),distance(b,refb[-1,d])])
    save('historical.csv','source d G W PD_A PD_B',hist)

if __name__=='__main__':
    import sys
    run('--quick' not in sys.argv)
