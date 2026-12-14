"""Check whether the data of two finite fidelity caps alone permit all signs positive."""
from spatial_verify import *
from later_explore import data
def witness(t,first,d,frac):
    z=here/'obstruction130'
    vals={}
    for p in (2,1):
        a=json.loads((z/f'dual_{p}.json').read_text());b=json.loads((z/f'rho_{p}.json').read_text())
        err=iv.mpf(['-0.00000002','0.00000002'])
        tab=iv.matrix([[cpl(nn(b['re'][i][j])/10**13+err,nn(b['im'][i][j])/10**13+err) for j in range(8)] for i in range(8)])
        scale=10**12
        T=iv.matrix([[cpl(nn(round(a['rT'][i][j]*scale))/scale,nn(round(a['iT'][i][j]*scale))/scale) for j in range(8)] for i in range(8)])
        T=(T+dagger(T))/2
        T=nn(frac)*T+(1-nn(frac))*iv.eye(8)
        V=T*tab*T;n=iv.sqrt(real_tr(V));V/=n*n
        # Fixed caps in this test; later radius improvements leave this claim intact.
        assert (t,first,d)==(130,'120',26)
        cap=nn('0.083085820' if p==2 else '0.039253527')
        overlap=real_tr(tab*T)/n
        excess=overlap-iv.sqrt(1-cap**2)
        v=[[real_tr(V*X) for X in row] for row in q]
        r=[iv.sqrt(sum(x*x for x in item)) for item in v]
        vals[p]=[h(y[2])-h(y0) for y,y0 in zip(v,r)]
        assert excess>0
        print('radius, overlap excess',p,pack(cap),pack(excess),flush=True)
    G=[a-b for a,b in zip(vals[2],vals[1])]
    print('positive candidate one-site gaps',list(map(pack,G)),flush=True)
    assert all(g>0 for g in G)
if __name__=='__main__':
    witness(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),sys.argv[4])
