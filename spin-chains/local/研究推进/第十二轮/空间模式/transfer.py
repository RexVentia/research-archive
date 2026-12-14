"""Check the two exact current identities on the full finite Hilbert space."""
import json
from pathlib import Path
import numpy as np

I = np.eye(2, dtype=complex)
X, Y, Z = (np.array(x, dtype=complex) for x in (
    [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]))
S = np.array([X, Y, Z])

def embed(A, n):
    return np.kron(A, np.eye((2**n)//len(A)))

def log_cut(A, eps=.12):
    # The exact identity holds for every spectral function, even a sharp cutoff.
    x, V = np.linalg.eigh(A)
    return (V*np.log(np.maximum(abs(x), eps))) @ V.conj().T

def coefficients(A):
    # Partial trace over last site, with identity or Pauli inserted.
    return np.einsum('kab,ibja->kij', np.array([I, X, Y, Z]),
                     A.reshape(len(A)//2, 2, len(A)//2, 2))/2

def check(N, q):
    d = 1-q
    u = q/d
    Id = np.eye(2**N)
    sig = [np.array([embed(np.kron(np.eye(2**j), s), N) for s in S])
           for j in range(N)]
    J = [a[1]@b[2] - a[2]@b[1] for a,b in zip(sig,sig[1:])]
    K = (Id-sig[0][2])/2 + sum((Id-sum(a@b))/4 for a,b in zip(sig,sig[1:]))
    f = np.sin(1.37*np.arange(N))
    f[-1] = 0.
    a = np.array([[1/(1+2*u)]])
    b = np.array([[[0]],[[0]], [[2*u/(1+2*u)]]])
    lin = nonlinear = rhs1 = rhs2 = 0
    for j,F in enumerate(J):
        A, B = embed(a,N), [embed(t,N) for t in b]
        def C(v,k):
            return v[1]@sig[k][2]-v[2]@sig[k][1]
        L = embed(log_cut(a),N)
        lin = lin + f[j]*A@sig[j][0]
        nonlinear = nonlinear + f[j]*L@sig[j][0]
        rhs1 = rhs1 + ((f[j]-(q+d**3)*f[j+1])*A@F
                       -d*d*f[j+1]*C(B,j+1)+d*(f[j+1]-f[j])*C(B,j))
        a,b = ((1-q*d)*np.kron(a,I)+d*sum(np.kron(t,s) for t,s in zip(b,S)),
               np.array([q*np.kron(t,I)+q*d*np.kron(a,s) for t,s in zip(b,S)]))
        c,*v = (embed(t,N) for t in coefficients(log_cut(a)))
        rhs2 = rhs2 + (f[j]*L-f[j+1]*c)@F + f[j+1]*(C(v,j)-C(v,j+1))
    err = [float(np.max(abs(2j*(K@O-O@K)-rhs))) for O,rhs in
           [(lin,rhs1),(nonlinear,rhs2)]]
    assert max(err) < 2e-12
    return dict(N=N,q=q,linear_max_abs=err[0],log_max_abs=err[1])

if __name__ == '__main__':
    result = [check(n,q) for n in (4,5,6) for q in (.55,.75,.93)]
    Path(__file__).with_suffix('.json').write_text(
        json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(len(result),'cases, max error',max(max(r['linear_max_abs'],
                                                  r['log_max_abs']) for r in result))
