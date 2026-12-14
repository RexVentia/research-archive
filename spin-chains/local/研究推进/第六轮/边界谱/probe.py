"""Cross-profile between the normalized P branch and its first string response."""
import csv,sys,math
from pathlib import Path
D=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(D.parents[1]/'第五轮/分支演化'))
from branches import initial,local,sweep,product,np

def chi(n,p):
    a=product(n,p)
    for j in range(n):
        out=[]
        for s in (0,1):
            z=np.zeros((7,7))
            for l,b in [(2,0),(3,3)]:
                for i in range(l):
                    v=(2*i-1)/(2*l-1)
                    z[b+i,b+i]=v
                    z[b+i,b+i+1]=(1-v)*s
                z[b+l,b+l]=1
            if j==0:z=z[3:4]-p*z[0:1]
            if j==n-1:z=z[:,2:3]+z[:,6:7]
            out.append(a[j][0,s,0]*z* (2/(p*math.sqrt(p*(1-p))) if j==0 else 1))
        a[j]=np.stack(out,axis=1)
    for j in reversed(range(1,n)):
        l,_,r=a[j].shape
        q,b=np.linalg.qr(a[j].reshape(l,-1).conj().T,mode='reduced')
        a[j]=q.conj().T.reshape(-1,2,r)
        a[j-1]=a[j-1]@b.conj().T
    assert abs(np.linalg.norm(a[0])-1)<1e-12
    return a

def run(n,rank,s,pnum,stop):
    p=pnum/4
    u,v=initial(n,p,True),chi(n,p)
    phase=np.exp(-.5j/s)
    loss=np.zeros(2)
    with (D/f'cross_N{n}_D{rank}_s{s}_p{pnum}.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('t d loss_u loss_v overlap_re overlap_im M X2 Im2 X Y Z IX IY IZ'.split())
        for i in range(stop*s+1):
            if i:
                for k,a in enumerate((u,v)):
                    a[0][:,1,:]*=phase
                    for direct in (True,False):loss[k]+=sweep(a,phase,rank,direct)
                    a[0][:,1,:]*=phase
            if i%(5*s):continue
            t=i//s
            top=min(n-1,max(26,math.ceil(2.5*math.sqrt(t))))
            x,r=local(u,u,top)
            y,_=local(v,v,0)
            z,h=local(v,u,top)
            assert np.max(abs(np.array([x,y])+loss-1))<1e-8
            r=(r/x).real
            h/=math.sqrt(x.real*y.real)
            z/=math.sqrt(x.real*y.real)
            if not i:assert abs(z)<1e-12
            for d in range(top+1):
                wr.writerow([t,d,*loss,z.real,z.imag,1-r[d]@r[d],h[d].real@h[d].real,h[d].imag@h[d].imag,*h[d].real,*h[d].imag])
            f.flush()
            if t%50==0:print(t,loss,abs(z),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
