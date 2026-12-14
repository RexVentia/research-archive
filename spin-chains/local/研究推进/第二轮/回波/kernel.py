"""Upper envelope of the end-projector commutator in all two-row sectors."""
from young import blocks, np
from pathlib import Path
from scipy.sparse import csr_matrix
import sys

HERE=Path(__file__).resolve().parent
GRID=32
STOP=11*GRID
ORDERS=5


def step_matrix(H,span):
    # Taylor exponential, with the scalar spectral midpoint removed.
    n = len(H)
    shift = 0.5*(span-2)
    x = 1j*(H-shift*np.eye(n))/GRID
    eye = np.eye(n,dtype=complex)
    y = eye
    for k in range(16,0,-1):
        y = eye+x@y/k
    return y


def spectral_upper(a):
    # Negative Gram residual is bounded by the Frobenius norm.
    # Cholesky on the padded largest eigenvalue is checked a posteriori.
    scale = np.linalg.norm(a)
    if scale < 1e-12:
        return scale+1e-14
    z = a/scale
    g = z.conj().T@z
    lam = np.linalg.eigvalsh(g)[-1]+1e-10
    gap = lam*np.eye(len(g))-g
    L = np.linalg.cholesky(gap)
    assert np.linalg.norm(L) < 40
    residual = np.linalg.norm(gap-L@L.conj().T)
    assert residual < 1e-10
    return scale*np.sqrt(lam+2e-8)+1e-14


def run(span):
    assert span in (11,12)
    # Each column contains a bound on an even derivative in operator norm.
    top = np.zeros((STOP+1,ORDERS))
    for H,R,inside,outside in blocks(span):
        assert len(H)<=572
        U = step_matrix(H,span)
        sparse = csr_matrix(H)
        part = np.zeros_like(top)
        for j in range(STOP+1):
            diff = R
            for power in range(2*ORDERS-1):
                if power%2==0:
                    a=diff[np.ix_(outside,inside)]
                    estimate=spectral_upper(a) if not power else np.linalg.norm(a)*(1+1e-10)
                    # Upper allowance for double precision projection and commutation.
                    part[j,power//2] = estimate+(j+1)*2e-9*32**power
                if power<2*ORDERS-2:
                    left=sparse@diff
                    diff=1j*(left-left.conj().T)
            R = U@R@U.conj().T
            R = (R+R.conj().T)/2
        top=np.maximum(top,part)
        print(span,len(H),top[4*GRID,0],flush=True)
    # Store rounded upper bounds. The scalar interpolation and convolution are exact.
    dest=HERE/f'derivatives_{span}.csv'
    np.savetxt(dest,np.ceil(top*(1+1e-12)*1e14).astype(object),fmt='%.0f',delimiter=',')


if __name__=='__main__':
    run(int(sys.argv[1]))
