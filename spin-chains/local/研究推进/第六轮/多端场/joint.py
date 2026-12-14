"""Combine orthogonal information and check a simple fixed (rational) direction."""
from score import *
X=read(D.parent/'边界谱/cross_N181_D20_s4_p2.csv','X Y Z IX IY IZ')
# Explore small integer weights using one earlier sample. All later times reuse them.
def keys(t,lo,hi):return [(t,d) for d in range(60) if lo<=(d+.5)/math.sqrt(t)<=hi]
def mean(g,ks):return np.mean([g[k] for k in ks],axis=0)
G=gamma(3,1)
def responses(ks):return np.array([mean(g,ks)-mean(A,ks) for g in W[:3]+[P]])
from itertools import product
V=np.array([c for c in product(range(-3,4),repeat=4) if any(c)])
v=V[np.argmax((V@responses(keys(100,1.45,1.70))[:,2])/np.sqrt(((V@G)*V).sum(1)))]
assert tuple(v)==(3,-3,1,1) and abs(v@G@v-33/20)<1e-12
print('fixed weights',v,'norm squared',v@G@v)
assert np.linalg.norm(v)>0
with (D/'joint.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow('band t d0 d1 base extra joint M_A Jbase Jjoint fixed_z Jfixed minusG'.split())
    for band,lo,hi in [('middle',1.45,1.70),('inner',1.2,1.60),('outer',1.6,1.85)]:
        for t in range(50,301,5):
            ks=keys(t,lo,hi);a=mean(A,ks);b=mean(B,ks);x=responses(ks)
            base=np.sum(x*np.linalg.solve(G,x))
            def J(v):return C(b)-h(a[2])+h(math.sqrt(max(0,1-v)))
            zz=v@x[:,2]/math.sqrt(v@G@v)
            extra=mean(X,ks)@mean(X,ks)/4 if t<=150 else None
            j=base+extra if extra!=None else None
            M=np.mean([1-A[k]@A[k] for k in ks])
            true=np.mean([C(B[k])-C(A[k]) for k in ks])
            w.writerow([band,t,ks[0][1],ks[-1][1],base,extra,j,M,J(base),J(j) if j!=None else None,zz,J(zz**2),true])
            if band=='middle' and t in (100,150,300):print(t,base,extra,M,J(base),J(j) if j else None,zz,J(zz**2),true)
