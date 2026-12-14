"""Direct finite-block cross-check for the exponent obstruction."""
import numpy as np
for m in range(4,13):
    f=np.sqrt(2/(m-1))*np.sin(np.pi*np.arange(m)/(m-1))
    f[-1]=0
    idx=np.arange(1<<m)
    for a in [.05,1/(100*np.log(m))]:
        v=np.zeros(len(idx));v[0]=1
        for i in range(m):
            for j in range(i):v[(1<<i)+(1<<j)]=a*f[i]*f[j]
        D=1+a*a*(1-(f**4).sum())/2
        assert abs(v@v-D)<1e-14
        v/=np.sqrt(D)
        e=z=0.
        for i in range(m):
            q=np.sum(v[(idx>>i)&1==1]**2)
            assert abs(q-a*a*f[i]**2*(1-f[i]**2)/D)<1e-15
            assert v@v[idx^(1<<i)]==0
            if i+1<m:
                pair=3<<i
                sw=np.where(((idx>>i)^(idx>>(i+1)))&1,idx^pair,idx)
                e+=np.linalg.norm(v-v[sw])**2/4
                z+=v@v[idx^pair]
        expected=a*a/(2*D)*np.sum(np.diff(f)**2*(1-f[:-1]**2-f[1:]**2))
        assert abs(e-expected)<1e-15 and e*m*m<.25
        assert z>=2*a*np.cos(np.pi/(m-1))/D-1e-14 and z>a/2
print('18 finite block tests passed')
