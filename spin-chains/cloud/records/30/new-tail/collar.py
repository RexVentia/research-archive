"""Rigorous half-line retracing error using exact short-collar commutators."""
import csv
from functools import cache
from fractions import Fraction as F
from math import factorial, isqrt, comb
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
S=2**96                       # dyadic for matrices
D=10**32                      # outward grid for scalar convolutions
def ceil(a,b=1):return -(int(-a)//int(b))
def ceil_frac(f,grid):return ceil(f.numerator*grid,f.denominator)
def rup(a,b,n,grid):
    low,high=0,2*grid
    while low+1<high:
        mid=(low+high)//2
        if b*mid**n>=a*grid**n:high=mid
        else:low=mid
    return high if a>0 else 0

def swap(i,j):return i^(((((i>>j)^(i>>(j+1)))&1))*(3<<j))
def matmul(x,y):
    ar,ai=x;br,bi=y
    return ar@br-ai@bi,ar@bi+ai@br
def substep(H,parts):
    n=H.shape[0];eye=np.eye(n,dtype=object)
    k=18;den=(2*parts)**k*factorial(k)
    T=eye.copy();coef=den
    er=eye*den;ei=eye*0
    for j in range(1,k+1):
        T=T@H;coef//=2*parts*j
        if j%2:ei += (1 if j%4==3 else -1)*coef*T
        else:er += (1 if j%4==0 else -1)*coef*T
    return (er*S+den//2)//den,(ei*S+den//2)//den
def bases(b,parts):
    nsites=b+1; bases=[]
    tail=F(b-2,parts)**19/factorial(19)
    assert tail*S<1
    for q in range(1,nsites):
        ids=[j for j in range(1<<nsites) if j.bit_count()==q]
        loc={m:j for j,m in enumerate(ids)};dim=len(ids);I=np.eye(dim,dtype=object)
        P=[I-I[[loc[swap(m,j)] for m in ids]] for j in range(b)]
        W=[]
        for j in [0,b-1]:
            a=[m for m in ids if (m>>j)&3==1]
            V=np.zeros((dim,len(a)),dtype=object)
            for l,m in enumerate(a):
                V[loc[m],l]=1;V[loc[swap(m,j)],l]=-1
            W.append(V)
        H=sum(P[1:-1],0*I);E=substep(H,parts)
        bases.append([E,(W[0]*S,0*W[0]),W[1],dim])
    return bases
def comm_bound(bases_,g):
    grid=10**13;out=0
    aden=2*S;cden=aden**2;bden=cden*cden
    for E,Y,W,dim in bases_:
        A=(W.T@Y[0],W.T@Y[1])   # denominator 2*S
        C=matmul((A[0].T,-A[1].T),A)
        C2=matmul(C,C)
        Q=(C[0]*cden-C2[0],C[1]*cden-C2[1])
        Q2=matmul(Q,Q);Q4=matmul(Q2,Q2)
        row=max((abs(Q4[0])+abs(Q4[1])).sum(axis=1))
        nom=rup(row,bden**4,8,grid)
        # ||Y-UW|| <= 10 dim g/S, ||C-C0|| <= 3||Y-UW||,
        # ||(C-C²)-(C0-C0²)|| <= 4||C-C0||.
        nom+=rup(120*dim*g,S,2,grid)
        out=max(out,nom)
    return min(F(1,2),F(out,grid))
def collar_table(b=6,parts=32):
    if b==2:
        # alpha=2||[h_j,h_{j+1}]||=sqrt(3)/2<.866026 (can use .867)
        return [min(D,ceil_frac(F(867*i,1000*parts),D)) for i in range(2*parts+1)]
    bases_=bases(b,parts);dy=F(1,parts);tally=F(0)
    first=F(0);table=[0]
    for g in range(1,parts*14):
        for by in bases_:
            E,Y,W,n=by
            assert F(10*n*g,S)<F(1,100)
            by[1]=tuple((v+S//2)//S for v in matmul(E,Y))
        nxt=comm_bound(bases_,g)
        # Linear interpolation in operator norm: ||[h_L,Q(t)]''||<=1.
        seg=min(F(1,2),(first+nxt)/2+dy*dy/8,
                (F(g,parts)**(b-2))/(2*factorial(b-2)))
        tally+=2*seg*dy;table.append(min(D,ceil_frac(tally,D)));first=nxt
        if tally>=1:break
    assert table[-1]==D
    return table
@cache
def kernels(b,parts):
    fn=HERE/f'kernel_{b}_{parts}.csv'
    if fn.is_file():
        with fn.open() as f:return tuple(int(r['upper_times_grid']) for r in csv.DictReader(f))
    return tuple(collar_table(b,parts))
def materialize(b,parts):
    vals=collar_table(b,parts)
    with (HERE/f'kernel_{b}_{parts}.csv').open('w') as fo:
        w=csv.writer(fo);w.writerow(('index','upper_times_grid'))
        w.writerows(enumerate(vals))
    return vals
def one_fold(vals,ker,parts):
    # Right endpoints bound increasing nonnegative inputs; saturated kernel tail is D.
    N=len(vals)-1;lim=len(ker)-1
    sums=[0]*(N+1)
    for j in range(1,N+1):sums[j]=sums[j-1]+vals[j]
    ret=[0]*(N+1)
    for j in range(1,N+1):
        lo=min(j,max(0,j-lim+1))
        lin=sums[lo]*D+sum(vals[k]*ker[j-k+1] for k in range(lo+1,j+1))
        ret[j]=min(D,ceil(lin,parts*D))
    return tuple(ret)
@cache
def _resp(r,k,b,parts,maxt):
    if k==0:
        den=factorial(r)*parts**r
        return tuple(min(D,ceil(D*j**r,den)) for j in range(parts*maxt+1))
    return one_fold(_resp(r,k-1,b,parts,maxt),kernels(b,parts),parts)
@cache
def response(n,d,b,parts,maxt):
    k,r=divmod(n-2-d,b)
    assert k>=0
    # Integrate last precursor only after all collar recursions, using F<=1/2.
    return one_fold(_resp(r,k,b,parts,maxt),(D,),parts)
@cache
def forward(n,parts,maxt,pnum):
    # Rounded exponential recurrence, using menu z and a positive Taylor upper bound.
    assert 1<=pnum<=2
    Nt=maxt*parts;ans=[D]* (Nt+1);ans[0]=0;B=n-1
    num=pnum*(4-pnum)
    amp=F(isqrt(num*10**40//32)+1,10**20)
    for m in range(21,101,1):
        z=F(m,20);beta=(z-1/z)/2;v=beta/parts
        expf=sum(v**j/factorial(j) for j in range(20))+v**20/factorial(20)/(1-v/21)
        fac=ceil_frac(expf,S);e=S;coef=amp/(z**B*beta)
        a,d=coef.numerator*D,coef.denominator*S
        for i in range(1,Nt+1):
            e=ceil(e*fac,S);ans[i]=min(ans[i],ceil((e-S)*a,d))
    return tuple(ans)
@cache
def volume(n,d,t,p_num=2,b=6,parts=32):
    t=F(t);M=32*ceil(t.numerator,32*t.denominator)
    assert (t*parts).denominator==1
    stop=int(t*parts)
    R=response(n,d,b,parts,M)
    A=forward(n,parts,M,p_num)
    s=sum(A[j]*R[stop-j+1] for j in range(1,stop+1))
    return F(ceil(s,parts*D),D)
def entropy_padding(row,p_num,d,purification_radius,trace_bound):
    # Return a rational upper bound on |Delta_inf-Delta_finite| for ONE preparation.
    p=HERE.parent
    for loc in ['next-certs/shortpaper-d15','next-certs/next-distance','next-certs/continuation']:
        path=str(p/loc)
        if path not in sys.path:sys.path.insert(0,path)
    from bell_sites import mixed_coord
    from decide import sqrtb, logb, D as G, entropy, ceilD
    t=F(trace_bound);E=F(purification_radius)
    if t==0:return F(0)
    if t>=F(1,2):return F(7,10)
    fallback=2*entropy(ceilD(t))[1]
    c=mixed_coord(row,d,E)[0]
    r=sqrtb(max(F(0),1-c*c))[1]+2*t
    if r>=1:return fallback
    q=(1-r)/(1+r);i=(q*G).__floor__()
    return min(fallback,-t*logb(i)[0]/G) if i else fallback
if __name__=='__main__':
    if sys.argv[1:2]==['kernel']:
        b=int(sys.argv[2]);parts=int(sys.argv[3]);print(b,parts,len(materialize(b,parts)),flush=True)
    else:
        for d in (25,26,27,30):
            for t in range(120,145,2):
                print(d,t,float(volume(114,d,t)),flush=True)
