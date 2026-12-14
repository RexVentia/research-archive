"""Finite open-chain TEBD from product states. Exploratory, no truncation enclosure."""
from pathlib import Path
import sys,time,csv,math
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'第三轮/长链'))
sys.path.insert(0,str(D.parents[1]/'第四轮/混合度'))
from evolve import product,sweep,profile,np
from screen import ident,step,populations
import evolve

# The original runs stopped at the last complete sample if gesdd failed.
# Longer future runs can switch only the failing decomposition to QR iteration.
_svd=evolve.svd
def stable(*args,**kw):
    try:return _svd(*args,**kw)
    except np.linalg.LinAlgError:
        if kw.get('lapack_driver')!='gesdd':raise
        kw['lapack_driver']='gesvd'
        print('gesdd failed, retrying this matrix with gesvd',flush=True)
        return _svd(*args,**kw)
evolve.svd=stable

def odd(x):
    return 2*math.floor(x/2)+1

def votes(a,top,mx):
    # Prefix majority over every odd length. Rows are vote +/-, columns target +/-.
    counts=[np.eye(1)]
    norm=np.linalg.norm(a[0])**2
    for j in range(mx):
        x=a[j]
        n=x.shape[-1]
        newer=[np.zeros((n,n),complex) for k in range(j+2)]
        for k,b in enumerate(counts):
            for s in (0,1):newer[k+s]+=step(b,x,s)
        counts=newer
        if j%2:continue
        q,p=sum(counts[:j//2+1]),sum(counts[j//2+1:])
        for d in range(j+1,top+1):
            v=a[d]
            table=np.stack([populations(l,v) for l in (q,p)])/norm
            assert table.min()>-1e-12 and abs(table.sum()-1)<1e-8
            yield [d,j+1,*table.ravel()]
            q,p=ident(q,v),ident(p,v)

def run(n,rank,s,p,stop):
    label=f'N{n}_D{rank}_s{s}_p{p}'
    start=time.monotonic()
    a=product(n,p/4)
    phase=np.exp(-.5j/s)
    loss=drift=0.
    with (D/(label+'.csv')).open('w',newline='') as f,(D/(label+'_diag.csv')).open('w',newline='') as g:
        out,diag=csv.writer(f),csv.writer(g)
        out.writerow('t d y cre cim small asym singlet'.split())
        diag.writerow('t norm loss sum_sqrt_loss charge energy tail_y maxrank norm_balance'.split())
        if p==2:
            h=(D/(label+'_votes.csv')).open('w',newline='')
            tab=csv.writer(h);tab.writerow('t d m pp pn np nn'.split())
        for i in range(1,s*stop+1):
            a[0][:,1,:]*=phase
            for direct in (True,False):
                e=sweep(a,phase,rank,direct)
                loss+=e;drift+=math.sqrt(e)
            a[0][:,1,:]*=phase
            if i%(s*5):continue
            t=i//s
            norm,r=profile(a)
            assert np.isfinite(r).all() and abs(norm+loss-1)<2e-8
            top=max(25,math.ceil(2.6*math.sqrt(t)))
            for d,v in enumerate(r[:top+1]):out.writerow([t,d,*v])
            diag.writerow([t,norm,loss,drift,r[:,0].sum(),r[0,0]+sum(r[:,5]),r[-1,0],max(x.shape[2] for x in a),norm+loss-1])
            if p==2 and t>=25:
                for v in votes(a,top,max(9,odd(1.15*math.sqrt(t)))):tab.writerow([t,*v])
                h.flush()
            f.flush();g.flush()
            if t%50==0:print(label,t,round(time.monotonic()-start,2),flush=True)
        if p==2:h.close()
if __name__=='__main__':run(*map(int,sys.argv[1:]))
