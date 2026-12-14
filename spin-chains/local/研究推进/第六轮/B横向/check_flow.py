"""Finite matrix identities in the three-site argument, independent of trajectories."""
from verify import swap,D,np,json
from functools import reduce
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.])
I=np.eye(8)
def at(A,j):return reduce(np.kron,[A if k==j else np.eye(2) for k in (2,1,0)])
def h(i,j):return (I-swap(3,i,j))/2
P=I-sum(h(i,j) for i,j in [(0,1),(1,2),(2,0)])*2/3
K=(I-at(Z,0))/2+h(0,1)+h(1,2)
out=[]
for A,B,C in ((X,Y,Z),(Y,Z,X),(Z,X,Y)):
    F=lambda i,j:at(A,i)@at(B,j)-at(B,i)@at(A,j)
    H=F(0,1)+F(1,2)+F(2,0)
    f=[0,.7,-.1]
    S=sum(f[j]*at(C,j) for j in range(3))
    rhs=sum((f[j]-f[j+1])*F(j,j+1)/2 for j in range(2))
    err=np.linalg.norm(1j*(K@S-S@K)-rhs)
    sym=np.linalg.norm(H@P)
    assert max(err,sym,np.linalg.norm(P@P-P))<1e-12
    out.append(dict(continuity=float(err),symmetric=float(sym),triangle_norm=float(np.linalg.norm(H,2))))
(D/'flow_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)

