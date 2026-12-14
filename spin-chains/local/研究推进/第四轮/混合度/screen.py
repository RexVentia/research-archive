"""Single-gap exploratory screen. Saved finite MPS centers only, no enclosure."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
from scipy.special import entr
import hashlib,csv,math

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
S=BASE/'第二轮'/'续算'
L=BASE/'第三轮'/'长链'
def read(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==path.with_suffix('.sha256').read_text().split()[0]
    with np.load(path) as z:
        prefix='site_' if 'site_0' in z else 'arr_'
        a=[z[prefix+str(i)] for i in range(34)]
    a[0]/=np.linalg.norm(a[0])
    return a
def step(x,v,s):
    w=v[:,s,:]
    return w.conj().T@x@w
def ident(x,v):
    return step(x,v,0)+step(x,v,1)
def populations(x,v):
    return np.array([np.trace(step(x,v,k)).real for k in (0,1)])
def transverse(b):
    l=np.eye(1)
    out=[]
    for v in b:
        z=2*np.trace(v[:,0,:].conj().T@l@v[:,1,:])
        out.append(np.array([z.real,z.imag]))
        l=ident(l,v)
    return out
def h(r):
    return entr((1+r)/2)+entr((1-r)/2)
def rows(tag,t,paths):
    a,b=map(read,paths)
    vec=transverse(b)
    init=[np.eye(1)]
    for v in a:init.append(ident(init[-1],v))
    # Fixed direction for every site and time, proportional to (4,-1).
    axis=np.array([4.,-1.])/np.sqrt(17)
    for start,m in [(0,1),(2,1),(0,5),(0,7),(0,9),(1,5),(1,7),(2,5)]:
        block=[init[start]]
        for v in a[start:start+m]:
            count=[np.zeros((v.shape[-1],v.shape[-1]),complex) for _ in range(len(block)+1)]
            for k,x in enumerate(block):
                for s in (0,1):count[k+s]+=step(x,v,s)
            block=count
        neg=sum(block[m//2+1:])
        for d in range(start+m,31):
            p=populations(neg,a[d])
            q=populations(init[d]-neg,a[d])
            neg=ident(neg,a[d])
            if d<12:continue
            table=np.stack([q,p],axis=1)
            assert abs(table.sum()-1)<1e-10 and table.min()>0
            c=-q[0]+q[1]+p[0]-p[1]
            x,y=vec[d]
            bfix=axis@vec[d]
            bopt=np.linalg.norm(vec[d])
            det=4*np.linalg.det(np.sqrt(table))**2
            cond=entr(table).sum()-entr(table.sum(axis=0)).sum()
            yield [tag,t,d,start,m,*table.ravel(),c,x,y,bfix,bopt,det,
                det+bopt*bopt-1,np.log(2)-h(c)-h(bfix),np.log(2)-cond-h(bopt)]
def all_rows():
    for t in [120,140,160,170,180]:
        yield from rows('extended',t,[L/f'extend_{p}_t{t}.npz' for p in (2,1)])
    for rank,s in [(32,4),(48,8)]:
        yield from rows(f'fresh{rank}',180,[L/f'N151_D{rank}_s{s}_p{p}_t180.npz' for p in (2,1)])
    for t in [136,137,138,138.25]:
        yield from rows('high150',t,[S/f'high_{p}_{t}.npz' for p in (2,1)])
if __name__=='__main__':
    fields='run t d start m pp pn np nn c Bx By b_fixed b_opt mix_floor W_floor fano_margin_nat conditional_margin_nat'.split()
    with (HERE/'screen.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(fields)
        w.writerows(all_rows())
