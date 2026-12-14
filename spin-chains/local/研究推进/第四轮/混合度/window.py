"""Forward exploratory single-gap test. No exact trajectory error enclosure."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.dont_write_bytecode=True
from screen import HERE,L,step,ident,populations
import numpy as np,csv,hashlib
sys.path.insert(0,str(L))
from evolve import sweep

D=24
beta=1.8
fields=np.array([[4,0,-3,-4,-6,-6,-6],[7,6,5,3,2,0,-1]])/10
axis=np.array([4.,-1.])/np.sqrt(17.)
def load(rank,p):
    src=L/f'N151_D{rank}_s{4 if rank==32 else 8}_p{p}_t180.npz'
    assert hashlib.sha256(src.read_bytes()).hexdigest()==src.with_suffix('.sha256').read_text().split()[0]
    with np.load(src) as z:return [z[f'arr_{j}'] for j in range(151)]
def count(block,v):
    res=[np.zeros((v.shape[-1],v.shape[-1]),complex) for _ in range(len(block)+1)]
    for k,x in enumerate(block):
        for s in (0,1):res[k+s]+=step(x,v,s)
    return res
def stats(a):
    v=[np.eye(1)]
    for x in a[:9]:v=count(v,x)
    table=np.zeros((2,7,2))
    for i,l in enumerate([sum(v[:5]),sum(v[5:])]):
        for x in a[9:D-3]:l=ident(l,x)
        w=[l]
        for x in a[D-3:D]:w=count(w,x)
        for s in (0,1):
            y=[step(x,a[D],s) for x in w]
            for x in a[D+1:D+4]:y=count(y,x)
            table[i,:,s]=[np.trace(x).real for x in y]
    assert abs(table.sum()-np.linalg.norm(a[0])**2)<1e-9 and min(table.ravel())>=0
    return table/table.sum()
def signal(b):
    l=np.eye(1)
    for x in b[:D]:l=ident(l,x)
    v=b[D]
    z=2*np.trace(v[:,0,:].conj().T@l@v[:,1,:])/np.linalg.norm(b[0])**2
    return axis@[z.real,z.imag]
def evolve(rank,steps):
    a,b=load(rank,2),load(rank,1)
    phase=np.exp(-.5j/steps)
    loss=np.zeros(2)
    with (HERE/f'window_{rank}.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('t normA normB lossA lossB c b score'.split()+[f'p{i}{k}{s}' for i,k,s in np.ndindex(2,7,2)])
        norm=np.array([np.linalg.norm(x[0])**2 for x in (a,b)])
        for j in range(32*steps+1):
            if j:
                for i,x in enumerate([a,b]):
                    x[0][:,1,:]*=phase
                    for direct in [True,False]:loss[i]+=sweep(x,phase,rank,direct)
                    x[0][:,1,:]*=phase
            now=np.array([np.linalg.norm(x[0])**2 for x in (a,b)])
            assert max(abs(now+loss-norm))<1e-8
            if j%(steps//4):continue
            p=stats(a)
            c=np.sum(p*np.array([[-1,1],[1,-1]])[:,None,:])
            z=signal(b)
            cost=np.log(2*np.cosh(fields))[:,:,None]-fields[:,:,None]*np.array([1,-1])
            score=beta*z-np.log(np.cosh(beta))-np.sum(p*cost)
            w.writerow([180+j/steps,*now,*loss,c,z,score,*p.ravel()])
            f.flush()
            if not j%(8*steps):print(rank,180+j/steps,c,z,score,flush=True)
if __name__=='__main__':evolve(int(sys.argv[1]),int(sys.argv[2]))
