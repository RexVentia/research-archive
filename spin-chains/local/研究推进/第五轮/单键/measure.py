"""Collect longitudinal block statistics and even correlations. Same finite trajectory as the vote experiment."""
import sys,os,csv,math
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'远区关联'))
from forward import np,product,sweep,step,ident

def transform(l,v):
    a,b=v[:,0,:],v[:,1,:]
    x,y=a.conj().T@l@a,b.conj().T@l@b
    c=a.conj().T@l@b
    return [x+y,c+c.conj().T,-1j*(c-c.conj().T),x-y]

def measure(a,t,loss,out,blocks):
    mass=np.linalg.norm(a[0])**2
    assert abs(mass+loss-1)<2e-8
    l=np.eye(1)/mass
    for d in range(math.ceil(2.25*math.sqrt(t))+1):
        mats=transform(l,a[d])
        if d>=.85*math.sqrt(t):
            r=np.array([np.trace(x).real for x in mats[1:]])
            T=np.array([[np.trace(x).real for x in transform(y,a[d+1])[1:]] for y in mats[1:]])
            out.writerow([t,d,mass,loss,*r,*T.ravel()])
            if t%25==0:
                q=[l]
                for m in range(1,17):
                    v=a[d+m-1];k=v.shape[2]
                    u=[np.zeros((k,k),complex) for _ in range(m+1)]
                    for i,x in enumerate(q):
                        for s in (0,1):u[i+s]+=step(x,v,s)
                    q=u
                    if m in (2,4,8,16):
                        p=np.array([np.trace(x).real for x in q])
                        assert abs(p.sum()-1)<1e-8 and p.min()>-1e-12
                        for i,b in enumerate(p):blocks.writerow([t,d,m,i,b])
        l=mats[0]

def run(n,rank,s,stop):
    a=product(n,.5);phase=np.exp(-.5j/s);loss=0.
    tag=f'N{n}_D{rank}_s{s}'
    with (D/(tag+'.csv')).open('w',newline='') as f,(D/(tag+'_blocks.csv')).open('w',newline='') as g:
        w,v=csv.writer(f),csv.writer(g)
        w.writerow('t d mass loss X Y Z XX XY XZ YX YY YZ ZX ZY ZZ'.split())
        v.writerow('t d m negatives probability'.split())
        for i in range(1,stop*s+1):
            a[0][:,1,:]*=phase
            for forward in (True,False):loss+=sweep(a,phase,rank,forward)
            a[0][:,1,:]*=phase
            if i%(5*s)==0 and i//s>=25:
                measure(a,i//s,loss,w,v);f.flush();g.flush()
                if i%(50*s)==0:print(i//s,loss,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
