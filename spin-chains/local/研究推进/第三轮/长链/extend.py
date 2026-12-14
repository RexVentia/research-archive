"""Continue archive #40 at theta=100 after appending 37 product spins.
The range/discard columns start at zero and cover the added gates only."""
import argparse,csv,hashlib,importlib.util,os,sys,time
from fractions import Fraction as F
from math import ceil,isqrt,sqrt
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第28格'))
from forward28 import WORK
N=151
S=12
D={1:40,2:48}
GRID=10**13

def engine(p):
    path=WORK/'large/work/refined/evolve.py'
    argv=sys.argv
    sys.argv=[str(path),str(p),'114',str(S),str(D[p]),'100','180']
    spec=importlib.util.spec_from_file_location('archived',path)
    e=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(e)
    sys.argv=argv
    e.saved.close()
    assert len(e.a)==114 and e.a[-1].shape[-1]==1
    spin=np.array([sqrt(1-p/4),sqrt(p/4)],complex).reshape(1,2,1)
    e.a.extend(spin.copy() for _ in range(N-114))
    e.n=N
    for x in e.a[1:]:
        mat=x.reshape(x.shape[0],-1)
        assert np.linalg.norm(mat@mat.conj().T-np.eye(len(mat)))<3e-12
    return e

def advance(e,inc,disc):
    e.a[0][:,1,:]*=e.ex
    for forward,indices in ((True,range(N-1)),(False,range(N-2,-1,-1))):
        squared=0
        for j in indices:
            residual,projection=e.gate(j,forward)
            squared+=(ceil(residual*GRID)+1)**2
            inc+=ceil(projection*GRID)+1
        disc+=isqrt(squared)+1
    e.a[0][:,1,:]*=e.ex
    return inc,disc

def mass(a):
    env=np.ones((1,1),complex)
    values=[]
    for v in a:
        x,y=v[:,0,:],v[:,1,:]
        env=x.conj().T@(env@x)+y.conj().T@(env@y)
        values.append(float(np.trace(env).real))
    return [values[0],min(values),max(values),values[-1]]

def run(p,end,resume):
    e=engine(p)
    inc=disc=0
    start=100*S
    t0=time.monotonic()
    table=HERE/f'extend_{p}.csv'
    mode='w'
    if resume is not None:
        with np.load(HERE/f'extend_{p}_t{resume}.npz') as z:
            e.a=[z[f'site_{j}'] for j in range(N)]
            start,inc,disc=map(int,z['bookkeeping'])
        with table.open() as f:
            last=list(csv.DictReader(f))[-1]
        assert start==resume*S==F(last['t'])*S
        assert F(last['range_error'])==F(inc,GRID) and F(last['discard_error'])==F(disc,GRID)
        t0-=float(last['seconds'])
        mode='a'
    with table.open(mode,newline='') as f:
        w=csv.writer(f)
        if not resume:
            w.writerow(['t','range_error','discard_error',*[f'{b}{j}' for j in range(39) for b in 'yu'],'mass0','min_mass','max_mass','mass150','seconds'])
        for i in range(start,end*S+1):
            if i>start:
                inc,disc=advance(e,inc,disc)
            elif resume:
                continue
            if i%(S//4):continue
            t=F(i,S)
            if t in (120,140,160,170,180) or t==end:
                path=HERE/f'extend_{p}_t{t}.npz'
                np.savez(path,bookkeeping=np.array([i,inc,disc],dtype=np.int64),**{f'site_{j}':v for j,v in enumerate(e.a)})
                path.with_suffix('.sha256').write_text(hashlib.sha256(path.read_bytes()).hexdigest()+'  '+path.name+'\n',encoding='utf8')
            seconds=round(time.monotonic()-t0,3)
            w.writerow([t,F(inc,GRID),F(disc,GRID),*e.read_profile(),*mass(e.a),seconds])
            f.flush()
            if not t%5:
                print(p,t,inc/GRID,disc/GRID,seconds,flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('p',type=int,choices=(1,2))
    parser.add_argument('--end',type=int,default=180)
    parser.add_argument('--resume',type=int)
    run(**vars(parser.parse_args()))
