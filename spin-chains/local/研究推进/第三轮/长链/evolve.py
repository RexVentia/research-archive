"""Exploratory real-time open XXX chain, from the exact tilted product preparation."""
import argparse,csv,hashlib,math,os,time
from pathlib import Path
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from scipy.linalg import svd
from scipy.special import entr

HERE=Path(__file__).resolve().parent

def product(n,p):
    a=np.array([math.sqrt(1-p),math.sqrt(p)],complex).reshape(1,2,1)
    return [a.copy() for _ in range(n)]

def sweep(a,phase,rank,forward):
    g0,g1=(1+phase)/2,(1-phase)/2
    loss=0.
    for j in (range(len(a)-1) if forward else range(len(a)-2,-1,-1)):
        x,y=a[j:j+2]
        l,_,m=x.shape
        r=y.shape[2]
        b=(x.reshape(2*l,m)@y.reshape(m,2*r)).reshape(l,2,2,r)
        b=(g0*b+g1*b.swapaxes(1,2)).reshape(2*l,2*r)
        u,s,v=svd(b,full_matrices=False,check_finite=False,lapack_driver='gesdd')
        k=min(rank,max(1,int((s>1.e-13).sum())))
        loss+=s[k:]@s[k:]
        x,y=u[:,:k],v[:k]
        if forward:y=s[:k,None]*y
        else:x=x*s[:k]
        a[j],a[j+1]=x.reshape(l,2,k),y.reshape(k,2,r)
    return loss

def profile(a):
    env=np.ones((1,1),complex)
    data=[]
    for j,x in enumerate(a):
        u,v=x[:,0,:],x[:,1,:]
        left,right=env@u,env@v
        norm=(np.vdot(u,left)+np.vdot(v,right)).real
        c=np.vdot(v,left)/norm
        y=np.vdot(v,right).real/norm
        r2=(1-2*y)**2+4*abs(c)**2
        assert -1e-10<=y<=1+1e-10 and r2<=1+1e-10
        e=(1-math.sqrt(min(1.,r2)))/2
        asym=entr(y)+entr(1-y)-entr(e)-entr(1-e)
        bond=0.
        if j+1<len(a):
            z=a[j+1]
            diff=u@z[:,1,:]-v@z[:,0,:]
            bond=np.vdot(diff,env@diff).real/(2*norm)
        data.append((y,c.real,c.imag,e,asym,bond))
        env=u.conj().T@left+v.conj().T@right
    return norm,np.array(data)

def go(n,pnum,rank,steps,end,save):
    assert steps%2==0 and n>1
    p=pnum/4
    a=product(n,p)
    phase=np.exp(-.5j/steps)
    loss=0.
    drift=0.
    label=f'N{n}_D{rank}_s{steps}_p{pnum}'
    start=time.monotonic()
    with (HERE/(label+'.csv')).open('w',newline='') as f,(HERE/(label+'_diag.csv')).open('w',newline='') as d:
        wr,dr=csv.writer(f),csv.writer(d)
        wr.writerow('t d y cre cim small asym singlet'.split())
        dr.writerow('t norm loss sum_sqrt_loss charge energy maxrank norm_balance seconds'.split())
        for i in range(steps*end+1):
            if i:
                a[0][:,1,:]*=phase
                for direction in (True,False):
                    ell=sweep(a,phase,rank,direction)
                    loss+=ell
                    drift+=math.sqrt(ell)
                a[0][:,1,:]*=phase
            if i%(steps//2):continue
            t=i/steps
            norm,values=profile(a)
            assert np.isfinite(values).all() and abs(norm+loss-1)<2e-8
            for j,row in enumerate(values[:min(n,81)]):
                wr.writerow([t,j,*row])
            elapsed=round(time.monotonic()-start,2)
            dr.writerow([t,norm,loss,drift,values[:,0].sum(),values[0,0]+values[:,5].sum(),max(x.shape[2] for x in a),norm+loss-1,elapsed])
            f.flush()
            d.flush()
            if t in save:
                path=HERE/f'{label}_t{t:g}.npz'
                np.savez(path,*a)
                path.with_suffix('.sha256').write_text(hashlib.sha256(path.read_bytes()).hexdigest()+'  '+path.name+'\n',encoding='utf8')
            if not t%10:
                print(label,t,loss,elapsed,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('pnum',type=int,choices=[1,2])
    p.add_argument('rank',type=int)
    p.add_argument('steps',type=int)
    p.add_argument('--n',type=int,default=151)
    p.add_argument('--end',type=int,default=180)
    p.add_argument('--save',nargs='*',type=int,default=[])
    go(**vars(p.parse_args()))
