import csv
import hashlib
from fractions import Fraction as F
from recompute import HERE, destination, np, root, upper
from dress_operators import bracket,add
from dress_readout import _Prefix,STEP_ERROR
def derivative(order,axis):
    k={}
    for j in range(28-order,28+order):
        m=3<<j
        add(k,{(m,0):-1,(m,m):1,(0,m):-1})
    bit=1<<28
    poly={(bit if axis!='Z' else 0,bit if axis!='X' else 0):1}
    for _ in range(order):
        poly=bracket(k,poly)
    words={}
    for (x,z),v in poly.items():
        power=(order+int(axis=='Y')-(x&z).bit_count())%4
        assert power in (0,2)
        mask=x|z
        start=(mask&-mask).bit_length()-1
        word=''.join('IXZY'[((x>>j)&1)+2*((z>>j)&1)] for j in range(start,mask.bit_length()))
        words[start,word]=F(v if power==0 else -v,4**order)
    return words,poly

def verify_constants():
    # In the real X^a Z^b convention, even orders are symmetric and odd
    # orders antisymmetric up to an overall phase. Bound their norm squared
    # by the maximum absolute row sum of the Gram matrix.
    for order,limit in enumerate((F('1.415'),3,F('7.08'),F('18.08')),1):
        _,poly = derivative(order,'Z')
        shift = 28-order
        ids = np.arange(2**(2*order+1),dtype=np.int64)
        mat = np.zeros((len(ids),len(ids)),dtype=np.int64)
        assert len(ids)*sum(map(abs,poly.values()))**2 < 2**62
        for (x,z),value in poly.items():
            signs = np.array([(-1)**int(i & (z>>shift)).bit_count() for i in ids])
            mat[ids^(x>>shift),ids] += value*signs
        assert int(abs(mat.T@mat).sum(axis=1).max()) <= (limit*4**order)**2


def measure(p,t):
    path = destination(p,t)
    with path.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==path.with_suffix('.sha256').read_text().split()[0]
    with np.load(path) as state:
        prefix = _Prefix(state,32)
    for order in (1,2,3):
        coords,errors = [],[]
        for axis in 'XYZ':
            words,_ = derivative(order,axis)
            coords.append(sum(c*prefix.expectation(j,w) for (j,w),c in words.items()))
            errors.append(sum(abs(c)*(j+len(w))*STEP_ERROR for (j,w),c in words.items()))
        norm = root(sum(x*x for x in coords))+root(sum(x*x for x in errors))
        yield [t,p,order,*coords,*errors,upper(norm)]


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify_constants()
    with (HERE/'rates.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['t','p','order','x','y','z','ex','ey','ez','norm_upper'])
        for t in (F(130),F('133.5'),F(134),F(135)):
            for p in (2,1):
                writer.writerows(measure(p,t))
                f.flush()
                print('checked',t,p,flush=True)
