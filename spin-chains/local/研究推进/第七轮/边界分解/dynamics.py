"""Independent short evolutions and local boundary correction from the spin-one circuit."""
import sys,csv,math
from pathlib import Path
D=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(D.parents[1]/'第五轮/分支演化'))
from branches import initial,product,local,sweep,np

def advance(a,field,step):
    h=np.exp(-.5j*step*field)
    a[0][:,1,:]*=h
    for direct in (True,False):sweep(a,np.exp(-.5j*step),20,direct)
    a[0][:,1,:]*=h

def corrected(a,top):
    # Incoming spin-one density and left density of a right-canonical state.
    jp=np.sqrt(2)*np.diag([1.,1.],1)
    J=np.array([(jp+jp.T)/2,(jp-jp.T)/(2j),np.diag([1.,0.,-1.])])
    R=(np.eye(6)+2*sum(np.kron(g,s) for g,s in zip(J,([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]))))/3
    env=np.zeros((3,1,3,1),complex)
    env[2,0,2,0]=1/np.vdot(a[0],a[0]).real
    # Use right environments because truncation can put the norm at site 0.
    cur=[np.array([0.,0.,-2.])]
    for j in range(top+1):
        t=np.einsum('AsBt,itk->AksBi',R.reshape(3,2,3,2),a[j],optimize=True)
        env=np.einsum('AksBi,BiCj,DlsCj->AkDl',t,env,t.conj(),optimize=True)
        cur.append(2*np.einsum('AkDk,mDA->m',env,J).real)
    return np.array(cur)

def run(p,steps,wr):
    n=50
    top=14
    a,b=initial(n,p,True),product(n,p)
    for i in range(10*steps+1):
        if i:
            advance(a,1,1/steps)
            advance(b,-1/3,1/steps)
        if i%steps or i//steps not in [0,1,3,6,10]:continue
        x,v=local(a,a,top)
        y,w=local(b,b,top)
        diff=(v/x-w/y).real
        cur=corrected(b,top)
        err=diff-cur[:-1]+cur[1:]
        if i==0:assert np.max(abs(err))<1.e-12
        wr.writerow([p,steps,i//steps,np.max(abs(err)),np.max(abs(diff)),np.sum(diff[:,2]),1-x.real,1-y.real])
with (D/'dynamics.csv').open('w',newline='') as f:
    wr=csv.writer(f)
    wr.writerow('p steps_per_time t max_corrected_error max_raw_difference sum_z_difference loss_branch loss_flipped'.split())
    for p in [.25,.5]:
        for steps in [8,16]:run(p,steps,wr)
