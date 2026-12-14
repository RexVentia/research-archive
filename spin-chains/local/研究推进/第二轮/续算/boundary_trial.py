"""A diagnostic of the energy-current commutator idea on the archived theta=135 states."""
from evolve29 import anchor_path,single_thread

single_thread()
import numpy as np

I=np.eye(2)
f=np.diag([0.,1.])
h=(np.eye(4)-np.eye(4)[[0,2,1,3]])/2
D=-1.5*(np.kron(f,I)+h)+6*np.kron(f,I)@h@np.kron(f,I)
R=-1.5*np.kron(f,f)-.75*h


def ends(a,left,right):
    pair=(a[0][0]@a[1].reshape(a[1].shape[0],-1)).reshape(4,-1)
    env=pair.conj().T@left@pair
    for site in a[2:-2]:
        env=sum(v.conj().T@env@v for v in (site[:,0,:],site[:,1,:]))
    pair=(a[-2].reshape(-1,a[-2].shape[2])@a[-1][:,:,0]).reshape(a[-2].shape[0],4)
    return np.sum((pair.conj().T@env@pair)*right).real


if __name__=='__main__':
    for p in (2,1):
        with np.load(anchor_path(p,135)) as z:
            a=[z[f'site_{j}'] for j in range(114)]
        identity=np.eye(4)
        norm=ends(a,identity,identity)
        old=ends(a,D@D,identity)
        new=ends(a,R@R,identity)+1.5*ends(a,R,h)+.75**2*ends(a,identity,h)
        print(p,np.sqrt(old/norm),np.sqrt(new/norm))
