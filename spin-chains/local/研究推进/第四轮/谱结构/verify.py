"""Check the common singular band construction. Python 3.10+, NumPy, SciPy."""
import csv
import itertools as it
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom

HERE = Path(__file__).resolve().parent


def blocks(m, c):
    v = c / (4 * math.sqrt(8.25))
    u = 2 * ((c - math.sqrt(3) / 16) / math.sqrt(9.1875) - 3.5 * v)
    h = (1 - u) / 2
    y = (0.5 - v) / (1 - u)
    a, b = (round(7 * m * (y + s * h / 2)) for s in (-1, 1))
    assert 0 <= a <= b <= 7 * m
    return a, b - a, 7 * m - b


def falling(x, r):
    return math.prod(x-i for i in range(r))


def indices(d):
    return [r for r in it.product(range(d+1), repeat=3) if sum(r) <= d]


def tail_moments(ns, t, H, plus):
    # Given prefix height H and t occupied tail sites, average signed tail sum.
    # For each block count tuple, twelve times the conditional second moment
    # is a polynomial in counts of degree <=4, quadratic in H.
    # Return E[F_tail], E[F_tail^2] by Newton interpolation, no sampling.
    n = sum(ns)
    d = {}
    for rs in indices(4):
        height = 0
        U = V = var12 = 0
        for b, l, sign in zip(ns, rs, (1, -1, 1)):
            f = b-l if plus else l
            U += 2*sign*f
            V += sign*f*(2*height+b-2*l+(0 if plus else 2))
            var12 += l*(b-l)*(b+1)
            height += b-2*l
        d[rs] = (U, V, 3*U*U, 6*U*V, 3*V*V+var12)
    coeff = [[0]*5 for _ in range(5)]
    for rs in indices(min(n, 4)):
        r = sum(rs)
        scale = math.prod(math.comb(b,k) for b,k in zip(ns,rs))
        for js in it.product(*(range(k+1) for k in rs)):
            s = scale * (-1)**(r-sum(js)) * math.prod(math.comb(k,j) for k,j in zip(rs,js))
            for i, x in enumerate(d[js]):
                coeff[r][i] += s*x
    u,v,a,b,d0 = sum(np.outer(np.broadcast_to(falling(t,r),t.shape)/falling(n,r), row)
                       for r,row in enumerate(coeff)).T
    return (u*H+v)/2, ((a*H+b)*H+d0)/12


def defects(m, p, c):
    n = 7*m
    ns = blocks(m, c)
    ls = np.arange(max(0, int(m*p-16*math.sqrt(m))), min(m, int(m*p+16*math.sqrt(m)))+1,
                   dtype=float)
    prob = binom.pmf(ls, m, p)
    assert abs(prob.sum()-1) < 1e-11
    H = m-2*ls
    vp = ls*(m-ls)*(m+1)/12
    out = {}
    for plus in (True, False):
        t = 2*m-ls-int(plus)
        f = math.sqrt(p/(1-p)) if plus else math.sqrt((1-p)/p)
        g = np.sqrt((t+1)/(n-t) if plus else (n-t+1)/t)
        mp = (m-ls)*H/2 if plus else ls*(H+2)/2
        mean2, second2 = tail_moments(ns, t, H, plus)
        mean = f*mp + g*mean2
        var = f*f*vp + g*g*(second2-mean2**2)
        assert var.min() > -1e-11*m**4
        out['plus' if plus else 'minus'] = math.sqrt(prob@((mean/m**2-c)**2+var/m**4))
        out['mean_' + ('plus' if plus else 'minus')] = float(prob@mean/m**2)
    assert abs(out['mean_plus']-out['mean_minus']) < 1e-11
    return out


def basis(N, k):
    return [sum(1<<j for j in xs) for xs in it.combinations(range(N), k)]


def hamiltonian(xs, N, k):
    ids = {x:i for i,x in enumerate(xs)}
    a = sp.dok_matrix((len(xs),len(xs)), dtype=float)
    for i,x in enumerate(xs):
        diag = (x&1) - (x>>(N-1))/(2*(N-2*k)+3)
        for j in range(N-1):
            if (x>>j)&3 in (1,2):
                diag += 0.5
                a[ids[x^(3<<j)],i] = -0.5
        a[i,i] = diag
    return a.tocsr()


def lowering(xs, ys, N, site=None):
    ids = {x:i for i,x in enumerate(ys)}
    a = sp.dok_matrix((len(ys),len(xs)), dtype=float)
    for i,x in enumerate(xs):
        H = 0
        for j in range(N):
            z = (x>>j)&1
            if z and site in (None,j):
                a[ids[x^(1<<j)],i] = H+0.5 if site is None else 1.
            H += 1-2*z
    return a.tocsr()


def state(xs, m, p, c):
    a,b,_ = blocks(m,c)
    mask = ((1<<b)-1)<<(m+a)
    v = []
    for x in xs:
        l = (x % (1<<m)).bit_count()
        t = (x>>m).bit_count()
        v.append((-1)**((x&mask).bit_count()) *
                 math.sqrt(p**l*(1-p)**(m-l)/math.comb(7*m,t)))
    return np.array(v)


def direct(m,c):
    N,k = 8*m,2*m
    xs,ys = basis(N,k), basis(N,k-1)
    A,B = (hamiltonian(s,N,k) for s in (xs,ys))
    Q,S = lowering(xs,ys,N), lowering(xs,ys,N,m-1)
    T = Q.T@Q/m**4
    errors = dict(intertwining=sp.linalg.norm(Q@A-B@Q), conserved=sp.linalg.norm(T@A-A@T))
    tilt = np.array([(2/3)**(m/2)*3**((x%(1<<m)).bit_count()/2) for x in xs])
    errors['tilt'] = np.linalg.norm(tilt*state(xs,m,.25,c)-state(xs,m,.5,c))
    details = []
    for p in (.5,.25):
        a,b = state(xs,m,p,c), state(ys,m,p,c)
        eps = defects(m,p,c)
        errors[f'norm_{p}'] = max(abs(x@x-1) for x in (a,b))
        errors[f'plus_{p}'] = abs(np.linalg.norm(Q@a/m**2-c*b)-eps['plus'])
        errors[f'minus_{p}'] = abs(np.linalg.norm(Q.T@b/m**2-c*a)-eps['minus'])
        errors[f'prefix_{p}'] = abs(b@S@a-math.sqrt(p*(1-p)))
        # Compare a nontrivial cut-prefix evolution with the original m-spin product.
        # For m <= 2 here, a full matrix in the physical prefix is inexpensive.
        def cut_h(words, length):
            h = np.zeros((len(words),len(words)))
            ids = {x:i for i,x in enumerate(words)}
            for i,x in enumerate(words):
                h[i,i] = x&1
                for j in range(length-1):
                    if (x>>j)&3 in (1,2):
                        h[i,i] += .5
                        h[ids[x^(3<<j)],i] = -.5
            return h
        words = list(range(1<<m))
        U = sp.linalg.expm(-.61j*sp.csr_matrix(cut_h(words,m)).tocsc()).toarray()
        s = np.kron([[0,1],[0,0]], np.eye(1<<(m-1)))
        O = U.conj().T@s@U
        v = np.array([math.sqrt(p**x.bit_count()*(1-p)**(m-x.bit_count())) for x in words])
        ids = {x:i for i,x in enumerate(ys)}
        val = sum(a[i]*b[ids[y]]*O[z,x%(1<<m)] for i,x in enumerate(xs) for z in words
                  if (y:=((x>>m)<<m)|z) in ids)
        errors[f'cut_{p}'] = abs(val-v@O@v)
        observed = 0.
        for t in (.07,.4,1.,2.):
            x = expm_multiply(-1j*t*A,a)
            y = expm_multiply(-1j*t*B,b)
            observed = max(observed,abs(np.vdot(Q@x,S@x)/(c*m*m)-np.vdot(y,S@x)))
        assert observed <= eps['plus']/c+1e-11
        details.append(dict(p=p, rms_Q2=float(np.linalg.norm(T@a-c*c*a)), 
                            max_amplitude_gap=float(observed), bound=eps['plus']/c))
    assert max(errors.values()) < 1e-10
    return dict(m=m, c=c, dimensions=[len(xs),len(ys)], residuals=errors, details=details)


def dilute():
    # Exact Green function comparison for k=2, using only integer matrices.
    rows = []
    for N in range(3,15):
        xs,ys = basis(N,2),basis(N,1)
        D = np.rint(2*lowering(xs,ys,N).toarray()).astype(np.int64)
        a,b = np.indices((N,N))
        G4 = -(2*np.minimum(a,b)+1)*(2*np.maximum(a,b)-3)
        C4 = 3+sum((2*i-3)**2 for i in range(1,N))
        I = np.eye(N,dtype=np.int64)
        scale = 2*(2*N-5)
        K = np.rint(scale*hamiltonian(ys,N,2).toarray()).astype(np.int64)
        assert np.array_equal(D@D.T+G4,C4*I)
        assert np.array_equal(K@G4,4*scale*I)
        rows.append(dict(N=N,C4=C4))
    return rows


def joint():
    # A small stress test with trial windows, independent of the asymptotic scale.
    from scipy.integrate import quad
    from functools import lru_cache
    xs,ys = basis(8,2),basis(8,1)
    A = hamiltonian(xs,8,2).toarray()
    Q = lowering(xs,ys,8).toarray()
    O = Q.T@lowering(xs,ys,8,0).toarray()
    Z = np.diag([1-2*(x&1) for x in xs])
    T = Q.T@Q
    _,F = np.linalg.eigh(A+np.sqrt(2)*T)
    E = np.diag(F.T@A@F)
    lam = np.diag(F.T@T@F)
    assert max(np.linalg.norm(A@F-F*E), np.linalg.norm(T@F-F*lam)) < 1e-10
    keep = (np.abs(lam-64)<13)&(E<1.9)
    V = F[:,keep]
    e,l = E[keep],lam[keep]
    gap = lambda x: x[:,None]-x
    g = gap(e)
    h = gap(l)
    omega = g.ravel()
    z = gap(omega)
    M = lambda x: np.where(np.abs(x)<1,(1-np.abs(x))*np.cos(np.pi*x)+np.sin(np.pi*np.abs(x))/np.pi,0)
    @lru_cache(None)
    def integral(x):
        if abs(x)>=1:
            return 0.
        f = lambda t: math.sqrt(2)*math.cos(math.pi*t)
        return quad(lambda t: f(t)*f(t+x),max(-.5,-.5-x),min(.5,.5-x),epsabs=1e-13)[0]
    Mi = np.vectorize(integral,otypes=[float])
    a,b = 2.3,2.7
    C = a*b/(b-a)
    G = C*(1/(a-1j*z)-1/(b-1j*z))
    ans = []
    for p in (.5,.25):
        amp = V.T@state(xs,1,p,2)
        raw = [np.outer(amp,amp)*(V.T@op@V) for op in ([O,Z] if p==.5 else [O])]
        v = np.stack([(r*M(h/1.35)*M(g/.91)).ravel() for r in raw])
        spectral = np.sum((v.T@v)*M(z/.21)*G).real
        # Integrate in time directly. Keep the frequency-difference smoothing
        # as a Gram matrix obtained by integrating the overlap of two cosines.
        w = np.stack([(r*Mi(h/1.35)*Mi(g/.91)).ravel() for r in raw])
        B = (w.T@w)*Mi(z/.21)
        def density(s):
            u = np.exp(1j*omega*s)
            return C*(np.exp(-a*s)-np.exp(-b*s))*np.vdot(u,B@u).real
        direct = quad(density,0,40,epsabs=1e-13,epsrel=1e-13)[0]
        assert abs(direct-spectral)<1e-11 and spectral>0
        ans.append(dict(p=p,spectral=float(spectral),integrated=direct))
    return dict(kept=int(keep.sum()),trials=ans)

if __name__ == '__main__':
    rows = []
    for m,c,p in it.product((1,2,4,16,64,256,1024,4096,16384,65536), (1,2,3), (.5,.25)):
        e = defects(m,p,c)
        rows.append(dict(m=m,c=c,p=p,blocks='/'.join(map(str,blocks(m,c))),**e,
                         scaled_plus=math.sqrt(m)*e['plus'], scaled_minus=math.sqrt(m)*e['minus']))
    with (HERE/'moments.csv').open('w',newline='',encoding='utf-8') as f:
        w = csv.DictWriter(f,rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    checks = [direct(m,c) for m,c in it.product((1,2),(1,2,3))]
    (HERE/'checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8')
    more = dict(joint=joint(),dilute=dilute())
    (HERE/'spectral.json').write_text(json.dumps(more,indent=2)+'\n',encoding='utf-8')
    print('moment rows',len(rows),'direct checks',len(checks),
          'max residual',max(max(x['residuals'].values()) for x in checks))
