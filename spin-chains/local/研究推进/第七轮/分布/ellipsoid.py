"""Exact marginal ellipsoid at fixed bipartite Pauli tensor. Compare identical 9-site windows."""
from common import *
I=np.eye(2)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
basis=np.array([[np.kron(x,y) for y in pauli] for x in pauli])
def matrix(T):
    R=(np.eye(4)+np.einsum('ij,ijab->ab',T,basis))/4
    p=np.linalg.eigvalsh(R)
    assert p[0]>-2e-9
    A=T@T.T+np.eye(3)*((1-(T*T).sum())/2+8*math.sqrt(np.prod(p.clip(0))))
    return R,A
def verify():
    rng=np.random.default_rng(1702);err=0.;tight=0.
    for rank in range(1,5):
        for _ in range(25):
            v=rng.normal(size=(4,rank))+1j*rng.normal(size=(4,rank))
            rho=v@v.conj().T;rho/=rho.trace()
            T=np.einsum('ab,ijba->ij',rho,basis).real;R,A=matrix(T)
            u=rng.normal(size=3);u/=np.linalg.norm(u)
            H=np.kron(np.einsum('i,iab->ab',u,pauli),I)
            p,U=np.linalg.eigh(R);s=(U*np.sqrt(p.clip(0)))@U.conj().T
            y,W=np.linalg.eigh(s@H@s)
            # Imaginary antisymmetric sign in a real magic basis, zero on numerical kernel.
            K=(W*np.where(abs(y)>1e-11,np.sign(y),0.))@W.conj().T
            trial=s@(np.eye(4)+K)@s;assert np.linalg.eigvalsh(trial)[0]>-1e-10
            T2=np.einsum('ab,ijba->ij',trial,basis).real
            err=max(err,np.max(abs(T2-T)),abs(trial.trace()-1))
            tight=max(tight,abs(abs(np.trace(trial@H))**2-u@A@u))
    print('random support checks',err,tight);assert err<1e-6 and tight<1e-6
def upper(r):
    T=np.array([float(r[x+y]) for x in 'XYZ' for y in 'XYZ']).reshape(3,3)
    v=np.array([float(r[x]) for x in 'XYZ'])
    R,A=matrix(T);p,U=np.linalg.eigh(A)
    assert np.linalg.eigvalsh(A-np.outer(v,v))[0]>-2e-8 and p[-1]<1+2e-8
    L=min(1.,max(0.,p[-1]));old=math.log(2)-h(math.sqrt(L))
    k=old/L if L>1e-10 else .500000001
    S=(U*np.sqrt(p.clip(0)))@U.T
    new=np.linalg.eigvalsh(S@np.diag([k,k,k-.5])@S)[-1]
    assert C(v)<=new+2e-8 and new<=old+2e-8
    return old,new
if __name__=='__main__':
    verify()
    rows=[];groups={}
    for rank,tag in tags.items():
        data={(int(r['t']),int(r['d'])):upper(r) for r in read(D/(tag+'_p2.csv')) if int(r['t'])%25==0}
        for r in read(D/'cluster.csv'):
            if int(r['k'])!=4 or int(r['rank'])!=rank:continue
            t,j=int(r['t']),int(r['center'])
            old,new=float(r['CBmean'])-np.mean([data[t,d] for d in range(j-4,j+5)],0)
            assert new<=float(r['minusG'])+2e-8
            z=[rank,t,j,r['phase'],int(r['group']),float(r['fixed']),old,new,float(r['minusG'])]
            rows.append(z);groups.setdefault((rank,r['phase'],z[4]),[]).append(z[5:])
    save(D/'tensor.csv','rank t center phase group fixed length_only ellipsoid minusG',rows)
    for key,v in sorted(groups.items()):
        if key[1]=='late':print(key,len(v),(np.array(v)>0).sum(0),np.round(np.median(v,axis=0),5))
