"""Two alternative boundary fields. Compare at the same site and same time."""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.special import entr
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'分支演化'))
from check_constants import I,root,at,log
from fractions import Fraction as F

def constants():
    a=I('-.18');v=list(map(I,['.85','-.35','.25']))
    r=root(sum(x*x for x in v));z=v[2]
    y=root(F(8,9))
    k=root(2)*at(y)*F(1,3)/y
    h=log(2)-y*at(y)-log(1-y*y)*F(1,2)
    g=[k+at(a),-k]+[x*at(r)/r for x in v];g[-1]-=at(z)
    intercept=log((1-r*r)/(1-z*z))*F(1,2)-log(2)+log(1-a*a)*F(1,2)+h-k/(3*root(2))
    approx=list(map(F,['.69939','-.88137','1.65913','-.68317','.23257']))
    loss=sum(max(abs(b.l-x),abs(b.h-x)) for b,x in zip(g,approx))
    assert intercept.l-loss>-F('1.94556')
    e=k/root(2);c=e*F(1,3)-h
    assert c.l>0 and (e*e/c).h<8 and e.h<1
    print('rounded intercept',float(intercept.l-loss),'slope, cost, factor',float(e.h),float(c.l),float((e*e/c).h))
    return np.array(approx,float)

def verify():
    # Local intertwining at the level of the commutator before taking the half-line limit.
    swap=np.eye(4)[[0,2,1,3]]
    n=np.diag([0.,1.]);I2=np.eye(2)
    for u in (.5,1.5,2.5,4.1):
        L=(u*np.eye(4)+swap)/(1+u)
        V=np.kron(I2,n)/(2*u)
        lhs=(np.eye(4)/(2*(1+u))+V@L-L@V)[:2]
        rhs=(I2+n/u)@L[:2]/(2*(1+u))
        assert np.max(abs(lhs-rhs))<1e-13
        # The boundary row contributes n/(2u(u+1)) after cancellation.
        h=np.kron(I2,(np.eye(4)-swap)/2)
        P=np.eye(8).reshape([2]*6).transpose(0,2,1,3,4,5).reshape(8,8)
        a=np.kron(L,I2);b=P@a@P
        assert np.max(abs(h@a@b-a@b@h-(b-a)/(2*(1+u))))<1e-13
    # Independent direct check of the two-removal distribution and Gram sums.
    g=lambda i:2/3*(1/3)**i
    r=lambda i:.4*.6**i
    for x in range(15):
        for y in range(x+1,25):
            q=1/3
            value=g(y)*r(x)+g(x)*(r(x)*g(y-x-1)+sum(r(j)*(1-q)*g(y-j-1) for j in range(x+1,y))+q*r(y))
            assert abs(value-2*g(x)*r(y))<1e-13
    j=np.arange(150);w=np.triu(2*g(j[:,None])*r(j),1);u=w.sum(0)+w.sum(1)
    assert np.allclose([w.sum(),g(j)@u,u@u+(w*w).sum()],[1,2/3,7/6],rtol=0,atol=1e-13)

def h(x):return entr((1-x)/2)+entr((1+x)/2)
def load(p,weak=False):
    a=np.genfromtxt(p,names=True,delimiter=',')
    return {(v['t'],v['d']):np.array([v[z] for z in 'XYZ'] if weak else [2*v['cre'],-2*v['cim'],1-2*v['y']]) for v in a}

if __name__=='__main__':
    verify();coeff=constants()
    A,B=[load(D.parent/'远区关联'/f'N431_D16_s2_p{p}.csv') for p in [2,1]]
    U,V=[load(D/f'field_{k}.csv',True) for k in [3,5]]
    rows=[]
    for t in range(25,201,5):
        for band,l,r in [('inner',1.2,1.6),('middle',1.45,1.70),('outer',1.6,1.85)]:
            ds=[j for j in range(60) if l*np.sqrt(t)<=j+.5<=r*np.sqrt(t)]
            a,u,v,b=[np.mean([table[t,j] for j in ds],axis=0) for table in (A,U,V,B)]
            x=np.sqrt(2)*abs(a[2]-u[2])
            assert x<1
            delta=np.stack([u-a,v-a])
            score=h(b[2])-h(np.linalg.norm(b))-h(a[2])+h(np.sqrt(1-x*x))
            affine=coeff@np.r_[a[2],u[2],b]-1.94556
            assert score>=affine
            rows.append(dict(t=t,band=band,first=min(ds),last=max(ds),z=a[2],z3=u[2],z5=v[2],
                Bx=b[0],By=b[1],Bz=b[2],affine=affine,entropy=score,
                mix_one=2*sum((a-u)**2),mix_two=np.trace(delta.T@np.array([[8.4,-4.8],[-4.8,3.6]])@delta)))
    with (D/'scores.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for b in ['inner','middle','outer']:
        v=[r for r in rows if r['band']==b and r['t']>=100]
        print(b,min(r['affine'] for r in v),v[-1])

