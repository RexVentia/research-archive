"""Reference against full evolution on six spins and replay all retained states."""
from evolve import HERE, np, csv, product,sweep,profile
from fractions import Fraction as F
import hashlib
from scipy.linalg import expm

def dense(n,p,t):
    dim=1<<n
    h=np.zeros((dim,dim))
    psi=np.zeros(dim)
    for i in range(dim):
        h[i,i]+=(i>>(n-1))&1
        psi[i]=(p**i.bit_count()*(1-p)**(n-i.bit_count()))**.5
        for j in range(n-1):
            if ((i>>j)^(i>>(j+1)))&1:
                h[i,i]+=.5
                h[i,i^(3<<j)]-=.5
    return (expm(-1j*t*h)@psi).reshape((2,)*n)

def exact_test():
    for p in (.25,.5):
        n=6
        exact=dense(n,p,3)
        errors=[]
        for s in (4,8,16):
            a=product(n,p)
            phase=np.exp(-.5j/s)
            for _ in range(3*s):
                a[0][:,1,:]*=phase
                sweep(a,phase,64,True)
                sweep(a,phase,64,False)
                a[0][:,1,:]*=phase
            norm,x=profile(a)
            psi=a[0]
            for z in a[1:]:psi=np.tensordot(psi,z,axes=([-1],[0]))
            psi=psi.reshape(exact.shape)
            assert abs(norm-1)<1e-11
            for j in range(n):
                m=np.moveaxis(psi,j,0).reshape(2,-1)
                rho=m@m.conj().T
                assert np.max(abs(np.array([rho[1,1].real,rho[0,1].real,rho[0,1].imag])-x[j,:3]))<1e-11
            errors.append(np.linalg.norm(psi-exact))
        assert all(3.9<a/b<4.1 for a,b in zip(errors,errors[1:]))
        print('six-spin vector errors at t=3',p,errors)

def states():
    files=sorted(HERE.glob('*.npz'))
    assert len(files)==15
    for path in files:
        stem,t=path.stem.rsplit('_t',1)
        is_ext=stem.startswith('extend_')
        assert hashlib.sha256(path.read_bytes()).hexdigest()==path.with_suffix('.sha256').read_text().split()[0]
        with np.load(path) as f:
            if is_ext:
                book=list(map(int,f['bookkeeping']))
            a=[f[('site_' if is_ext else 'arr_')+str(j)] for j in range(151)]
        for v in a[1:]:
            m=v.reshape(v.shape[0],-1)
            assert np.linalg.norm(m@m.conj().T-np.eye(len(m)))<3e-12
        norm,x=profile(a)
        with (HERE/(stem+'.csv')).open() as f:
            data=[r for r in csv.DictReader(f) if F(r['t'])==F(t)]
        if is_ext:
            assert len(data)==1
            r=data[0]
            assert book[0]==F(t)*12 and F(book[1],10**13)==F(r['range_error']) and F(book[2],10**13)==F(r['discard_error'])
            for j in range(39):
                assert abs(x[j,0]-float(r[f'y{j}']))<1e-11
                assert abs(np.linalg.norm(x[j,1:3])-float(r[f'u{j}']))<1e-11
        else:
            assert len(data)==81
            for j,r in enumerate(data):
                assert int(r['d'])==j
                assert np.max(abs(x[j]-np.array([float(r[k]) for k in ('y','cre','cim','small','asym','singlet')])))<1e-11
        print('verified',path.name,norm)

def ledgers():
    for p in (1,2):
        with (HERE/f'extend_{p}.csv').open() as f:
            data=list(csv.DictReader(f))
        assert len(data)==(385 if p==1 else 321)
        inc=disc=F(0)
        for i,r in enumerate(data):
            assert F(r['t'])==100+F(i,4)
            assert F(r['range_error'])>=inc and F(r['discard_error'])>=disc
            inc,disc=F(r['range_error']),F(r['discard_error'])
            assert 0.99<float(r['min_mass'])<=float(r['max_mass'])<1.01
            assert float(r['max_mass'])-float(r['min_mass'])<1e-10
        for rank,s in ((32,4),(48,8)):
            with (HERE/f'N151_D{rank}_s{s}_p{p}_diag.csv').open() as f:
                data=list(csv.DictReader(f))
            assert len(data)==361 and all(float(r['t'])==i/2 for i,r in enumerate(data))
            print('max abs balance, charge drift, energy drift',p,rank,*[
                max(abs(float(r[key])-target) for r in data) for key,target in
                [('norm_balance',0),('charge',151*p/4),('energy',p/4)]])
if __name__=='__main__':
    exact_test()
    ledgers()
    states()
