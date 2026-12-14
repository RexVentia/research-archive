"""Finite XXX product quenches. Record full Pauli one- and two-point moments,
and nine-site count histograms. No certified dynamics error bound."""
import sys,csv,math,time,io
from pathlib import Path
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'第五轮/单键'))
from measure import transform,product,sweep,np
from forward import profile
def counts(l,a):
    z=l[None,:,:]
    for v in a:
        x,y=v[:,0,:],v[:,1,:]
        b=x.conj().T@z@x;c=y.conj().T@z@y
        z=np.concatenate([b,np.zeros_like(b[:1])]);z[1:]+=c
    return z.trace(axis1=1,axis2=2).real
def run(n,rank,s,p,end):
    t0=time.monotonic()
    tag=f'N{n}_D{rank}_s{s}_p{p}'
    a=product(n,p/4);phase=np.exp(-.5j/s);loss=0
    with (D/(tag+'.csv')).open('w',newline='') as f,((D/(tag+'_blocks.csv')).open('w',newline='') if p==2 else io.StringIO()) as g:
        w,b=csv.writer(f),csv.writer(g)
        w.writerow('t d mass loss energy tail X Y Z XX XY XZ YX YY YZ ZX ZY ZZ'.split())
        b.writerow(['t','d','length']+['p'+str(i) for i in range(18)])
        for i in range(1,end*s+1):
            a[0][:,1,:]*=phase
            for forward in (True,False):loss+=sweep(a,phase,rank,forward)
            a[0][:,1,:]*=phase
            if i%(5*s):continue
            t=i//s;mass,r=profile(a)
            assert abs(mass+loss-1)<2e-8
            e=r[0,0]+sum(r[:,5])
            l=np.eye(1)/mass
            for d in range(math.ceil(2.8*math.sqrt(t))+12):
                m=transform(l,a[d]);x=np.array([np.trace(v).real for v in m[1:]])
                assert np.linalg.norm(x-[2*r[d,1],-2*r[d,2],1-2*r[d,0]])<1e-8
                y=[np.trace(z).real for v in m[1:] for z in transform(v,a[d+1])[1:]]
                w.writerow([t,d,mass,loss,e,r[-1,0],*x,*y])
                if p==2 and t%25==0 and d<=math.ceil(2.35*math.sqrt(t)):
                    for size in (5,9,17):
                        q=counts(l,a[d:d+size]);assert q.min()>-1e-11 and abs(sum(q)-1)<1e-8
                        b.writerow([t,d,size,*q,*([0.]*(17-size))])
                l=m[0]
            f.flush();g.flush()
            if t%50==0:print(tag,t,loss,e,round(time.monotonic()-t0),flush=True)

if __name__=='__main__':run(*map(int,sys.argv[1:]))
