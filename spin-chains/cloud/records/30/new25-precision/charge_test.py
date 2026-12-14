from spatial import *
from later_explore import data
def cap_cov(t,p,idx,kind):
    file,e,_=data(t,p,kind);a=np.load(file);O=[]
    inp=moments(p,file,min(idx),max(idx))
    for j in idx:
        v=inp[-1][j-min(idx)]
        r=np.linalg.norm(v);g=np.arctanh(r)*v/r;g[-1]-=np.arctanh(v[-1])
        O.append(np.einsum('s,sij->ij',g,pauli))
    I=np.eye(2);n=np.diag([0.,1.])-p/4*I
    E=np.ones((1,1),complex);S=0*E;Q=[0*E for _ in idx];C=[0*E for _ in idx]
    for j in range(len(a.files)):
        A=a[f'arr_{j}'];lastS=S
        S=apply(S,A,I)+apply(E,A,n)
        for k,i in enumerate(idx):
            if j==i:
                C[k]=apply(C[k],A,I)+apply(Q[k],A,n)+apply(lastS,A,O[k])+apply(E,A,(n@O[k]+O[k]@n)/2)
                Q[k]=apply(Q[k],A,I)+apply(E,A,O[k])
            else:
                C[k]=apply(C[k],A,I)+apply(Q[k],A,n)
                Q[k]=apply(Q[k],A,I)
        E=apply(E,A,I)
    mu=S.item().real/E.item().real
    cov=np.array([(c.item().real/E.item().real-mu*q.item().real/E.item().real) for c,q in zip(C,Q)])
    sd=(114*p/4*(1-p/4))**.5
    print(t,p,idx,'central charge error',mu,'sd',sd,'covariance',cov,'scaled',cov/sd,'sd Grad',np.sqrt(np.diag(inp[-2])),flush=True)
if __name__=='__main__':
    for p in (2,1):cap_cov(int(sys.argv[1]),p,[25,26,27,28],sys.argv[2])
