"""Two-site certificates with rational spectral and radius bounds."""
import os,sys,json,hashlib,csv
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.dont_write_bytecode=True
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import numpy as np
D=Path(__file__).resolve().parent
R=D.parents[1]
S=R/'第二轮'/'续算'
sys.path.insert(0,str(R/'第28格'))
from dress_readout import _Prefix,WORD_ERROR
N=10**12
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])],complex)
PAIRS=[np.kron(a,b) for a in P for b in P]
def lo(x):return F(isqrt(int(x*N*N)),N)
def hi(x):return lo(x)+F(1,N)
def down(x):
    v=int((x*10**9).__floor__())
    return ('-' if v<0 else '')+f'{abs(v)//10**9}.{abs(v)%10**9:09d}'
def state(p,t):
    j=json.loads((S/f'high_budget_{p}_{t}.json').read_text(encoding='utf8'))['29']
    file=S/f'high_{p}_{t}.npz'
    assert hashlib.sha256(file.read_bytes()).hexdigest()==j['sha256']
    with np.load(file) as z:x=_Prefix(z,30)
    return x,F(j['ordinary']),F(j['echo_volume'])
def spectrum(T):
    # N*(I+sum Tij*Pauli_i*Pauli_j) has exact integral complex entries.
    A=np.eye(4,dtype=object)*N;B=np.zeros((4,4),dtype=object)
    for t,p in zip(T,PAIRS):
        A+=t*p.real.astype(int).astype(object);B+=t*p.imag.astype(int).astype(object)
    G=np.block([[A,-B],[B,A]])
    assert np.array_equal(G,G.T)
    traces=[0];H=np.eye(8,dtype=object);coef=[1]
    for i in range(1,5):
        H=H@G
        traces.append(H.trace()//2)
        u=-sum(coef[-j]*traces[j] for j in range(1,i+1))
        assert u%i==0
        coef.append(u//i)
    def poly(x):return (((x+coef[1])*x+coef[2])*x+coef[3])*x+coef[4]
    mid=np.linalg.eigvalsh(np.asarray(A,dtype=float)+1j*np.asarray(B,dtype=float))[::-1]
    assert min(-np.diff(mid))>10
    for m in mid:
        j=round(float(m));assert poly(j-3)*poly(j+3)<0
    # Include the independent Pauli readout errors via the operator norm.
    return [F(round(float(m))+3,4*N)+9*(WORD_ERROR+F(1,N))/4 for m in mid]
def bound(p,r,v):
    # Select tangent weights near the worst point of the spherical cap.
    x=np.sqrt(np.array(p,float));x/=np.linalg.norm(x)
    y=x[[1,0,3,2]];m=x@y
    z=np.sqrt(1-float(r)**2)*x+float(r)*(y-m*x)/np.sqrt(1-m*m)
    a=F(round(100000*z[0]/z[1]),100000)
    b=F(round(100000*z[2]/z[3]),100000)
    w=[1/a,a,1/b,b]
    # Rational grid optimization of the Cauchy multiplier.
    def cost(lam):
        return lam-(1-r*r)/sum(q/(lam-u) for q,u in zip(p,w))+v*(max(w)-min(w))
    val,lam=min((cost(max(w)+F(i,50)),max(w)+F(i,50)) for i in range(1,501))
    assert val>0
    return max(F(),1-val**2),a,b,lam
def bmin(B,d):
    x,r,v=B
    b=lo(sum(x.expectation(d,k)**2 for k in 'XY'))-2*WORD_ERROR
    assert 0<b<1
    return max(F(0),b*(1-2*r*r)-2*r*hi(1-b*b)-2*v)**2
def main():
    rows=[];pairs=[]
    for t in ['138.25']:
        A,r,v=state(2,t);B=state(1,t)
        for d in range(6,29):
            T=[round(N*A.expectation(d,x+y)) for x in 'XYZ' for y in 'XYZ']
            p=spectrum(T)
            M,a,b,lam=bound(p,r,v)
            # The two-site average needs only the Frobenius norm of T.
            delta=r+v
            purity=sum(q*q for q in p)+2*p[0]*delta+2*delta**2
            avg=1-2*purity
            bavg=(bmin(B,d)+bmin(B,d+1))/2
            pairs.append(dict(t=t,left=d,M_pair_lower=down(avg),B_pair_lower=down(bavg),W_pair_lower=down(avg+bavg-1)))
            for j in (d,d+1):
                y=bmin(B,j)
                rows.append(dict(t=t,left=d,d=j,T_scaled=' '.join(map(str,T)),spectrum_upper=' '.join(map(str,p)),
                    a=str(a),b=str(b),lam=str(lam),M_lower=down(M),B_lower=down(y),W_lower=down(M+y-1)))
                if M+y>1:print(d,j,down(M),down(y),down(M+y-1),flush=True)
    assert {int(q['d']) for q in rows if F(q['W_lower'])>0}==set(range(15,26))
    with (D/'pairs.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=pairs[0]);w.writeheader();w.writerows(pairs)
    with (D/'bounds.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
