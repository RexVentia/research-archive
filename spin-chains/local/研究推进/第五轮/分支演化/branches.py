"""Separate finite-chain evolution of the two boundary components and local interference."""
import csv,sys,os,math
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'第三轮/长链'))
from evolve import product,sweep,np

def initial(n,p,zero):
    # Row state (1, alternating prefix occupation, accumulated F).
    # Truncate F after 40 sites; the omitted absolute sum is < 2e-17.
    k=min(40,n)
    a=product(n,p)
    for j in range(k):
        t=np.stack([a[j][0,s,0]*np.array([[1,(-1)**j*s,0],[0,1,8*s/(3**(j+1))],[0,0,1]],complex) for s in range(2)],axis=1)
        if j==0:t=t[:1]
        if j==k-1:t=t@np.array([[0],[0],[1]] if zero else [[1],[0],[-1]])
        a[j]=t
    # Right orthonormalize without truncating.
    for j in range(k-1,0,-1):
        l,_,r=a[j].shape
        q,b=np.linalg.qr(a[j].reshape(l,-1).conj().T,mode='reduced')
        a[j]=q.conj().T.reshape(-1,2,r)
        a[j-1]=a[j-1]@b.conj().T
    m=np.linalg.norm(a[0])
    assert abs(m*m-(p*p if zero else 1-p*p))<1e-12
    a[0]/=m
    return a

def local(a,b,top):
    # <a|Pauli|b>. Right environments are needed between distinct trajectories.
    right=np.ones((1,1),complex)
    keep={}
    for j in reversed(range(len(a))):
        if j<=top:keep[j]=right
        right=sum(b[j][:,s,:]@right@a[j][:,s,:].conj().T for s in (0,1))
    v=np.ones((1,1),complex);out=[]
    for j in range(top+1):
        h=[a[j][:,u,:].conj().T@v@b[j][:,s,:] for u,s in [(0,0),(0,1),(1,0),(1,1)]]
        uu,uv,vu,vv=[np.trace(x@keep[j]) for x in h]
        assert abs(uu+vv-right.item())<1e-9
        out.append([uv+vu,-1j*(uv-vu),uu-vv])
        v=h[0]+h[3]
    return right.item(),np.array(out)

def run(n,rank,s,pnum,stop):
    p=pnum/4;w=p*p
    a,b=initial(n,p,True),initial(n,p,False)
    phase=np.exp(-.5j/s);loss=np.zeros(2)
    with (D/f'N{n}_D{rank}_s{s}_p{pnum}.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('t d loss0 loss1 overlap_re overlap_im X0 Y0 Z0 X1 Y1 Z1 CX CY CZ IX IY IZ'.split())
        for i in range(stop*s+1):
            if i:
                for k,u in enumerate((a,b)):
                    u[0][:,1,:]*=phase
                    for direct in (True,False):loss[k]+=sweep(u,phase,rank,direct)
                    u[0][:,1,:]*=phase
            if i%(5*s):continue
            t=i//s;top=min(n-1,max(26,math.ceil(2.5*math.sqrt(t))))
            x,r=local(a,a,top);y,v=local(b,b,top);z,h=local(a,b,top)
            assert np.max(abs(np.array([x,y])+loss-1))<1e-8
            r=(r/x).real;v=(v/y).real;h/=math.sqrt(x.real*y.real);z/=math.sqrt(x.real*y.real)
            if not i:
                assert abs(z)<1e-12
                assert np.max(abs(w*r+(1-w)*v+2*math.sqrt(w*(1-w))*h.real-[2*math.sqrt(p*(1-p)),0,1-2*p]))<1e-11
            for d in range(top+1):wr.writerow([t,d,*loss,z.real,z.imag,*r[d],*v[d],*h[d].real,*h[d].imag])
            f.flush()
            if t%50==0:print(t,loss,abs(z),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
