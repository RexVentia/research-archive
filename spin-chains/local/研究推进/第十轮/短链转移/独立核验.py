"""移动截点的局部等式核验。运行 python -X utf8 独立核验.py，仅需 NumPy。"""
import json
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

I = np.eye(2, dtype=complex)
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
kron = np.kron
out = {}


def comm(a, b):
    return a @ b - b @ a


def norm(a):
    return float(np.linalg.norm(a, 2))


def zero(name, a):
    err = norm(a)
    assert err < 2e-11, (name, err)
    out[name] = max(out.get(name, 0.0), err)


def swap(n, a, b):
    """用基矢置换构造交换矩阵，最左张量因子为第 0 位。"""
    return np.eye(2**n).reshape([2]*n+[2**n]).swapaxes(a, b).reshape(2**n, -1)


def cut(j, m, k):
    # 实验室 Z 基。第 0 位辅助，其余 j+1 位物理，末位是跨截点键的右邻。
    a = np.sqrt([(1+m)/2, (1-m)/2])[:, None]
    b = a[::-1].copy()
    b[1] *= -1
    dim = 2**(j+1)
    E = np.eye(2*dim)
    H = kron(I, kron(np.diag([0., 1.]), np.eye(dim//2)))
    for t in range(1, j+1):
        edge = (E-swap(j+2, t, t+1))/2
        H += edge
    q = np.exp(1j*k)
    delta = 1-q
    D = np.diag([1, (1-3*q)/(1+q)])
    V = E.copy()
    W = E.copy()
    for t in range(1, j+1):
        P = swap(j+2, 0, t)
        M0 = W @ kron(D, np.eye(dim)) @ V
        L = q*E + delta*P
        V = V @ L
        W = L @ W
    M = W @ kron(D, np.eye(dim)) @ V
    C = comm(H, M)
    bulk = delta**2 * comm(M0, P)/2
    A = comm(edge, P)
    first = delta * (A @ M0 + M0 @ A)
    second = delta**2 * comm(edge, (P-E) @ M0 @ (P-E))
    zero("commutator", C-bulk-comm(edge, M))
    zero("edge_expansion", C-bulk-first-second)
    insert = kron(np.eye(dim//4), kron(a, a))
    vacuum = np.ones((1, 1))
    for _ in range(j+1):
        vacuum = kron(vacuum, a)
    for label, v, fac, rate in [
        ("aa", a, 1, 0), ("ba", b, q**(-j), np.cos(k)-1)
    ]:
        def read(X):
            return fac * kron(v.T, np.eye(dim)) @ X @ kron(a, np.eye(dim))

        def project(X):
            return insert.T @ read(X) @ insert

        zero(label+"_initial", vacuum.T @ read(M) @ vacuum - v.T @ D @ a)
        zero(label+"_first_compression", project(first))
        zero(label+"_bulk_compression", project(bulk-rate*M))
        zero(label+"_residual_compression", project(C-rate*M-first))
        if k:
            name = label+"_max_residual_over_k2"
            out[name] = max(out.get(name, 0.0), norm(read(C-rate*M-first))/k**2)


def povm(M):
    # M 在辅助位和任一先前物理位上，可纠缠且无需自伴。
    M = M/norm(M)
    T = kron(M, I)
    A = [kron(s, I) for s in pauli]
    B = np.eye(8) - swap(3, 0, 2)
    # 六个八面体顶点对球面三次及以下多项式精确。
    # 同一点用于两程。由于 exp(ikH) 对 n 仿射，连有限 k 积分也精确。
    samples = []
    for a, s in zip(A, pauli):
        for sign in (1, -1):
            H = (np.eye(4)-3*sign*a)/2
            samples.append((H, (I+sign*s)/6))
    zero("povm_constant", sum(kron(M, e) for h, e in samples)-T)
    zero("povm_linear", sum(kron(h@M+M@h, e) for h, e in samples)-(B@T+T@B))
    classical2 = -sum(kron((h@h@M+M@h@h)/2+h@M@h, e) for h, e in samples)
    quantum2 = -(B@T+T@B)/2-B@T@B
    # [k^2](经典-量子)，用 Pauli 乘法复核球积分的三次矩计算。
    predicted = -2*T - sum(kron(a@M@a, I) for a in A)/2
    for i in range(3):
        j, l = (i+1) % 3, (i+2) % 3
        predicted += 0.25j*kron(A[i]@M@A[j]-A[j]@M@A[i], pauli[l])
    zero("povm_quadratic_formula", classical2-quantum2-predicted)
    assert norm(predicted) <= 5+1e-12

    def gap(k):
        collected = np.zeros_like(T)
        for h, e in samples:
            # H 本征值 -1 和 2，直接按投影计算酉指数。
            p = (h+np.eye(4))/3
            U = np.exp(-1j*k)*(np.eye(4)-p) + np.exp(2j*k)*p
            collected += kron(U@M@U, e)
        L = np.eye(8)+np.expm1(1j*k)*B
        return collected-L@T@L

    errors = []
    for k in (0.04, 0.02, 0.01, 0.005, 0.0025):
        # 对称差去除三阶项。除 k^2 后偏差应每次约缩至四分之一。
        errors.append(norm((gap(k)+gap(-k))/(2*k*k)-predicted))
    assert all(0.24 < y/x < 0.26 for x, y in zip(errors, errors[1:]))
    return {"quadratic_norm": norm(predicted), "centered_errors": errors}


if __name__ == "__main__":
    for j in range(1, 6):
        for m in (0, 0.17, 0.5):
            for k in (0, -0.31, 0.23, 0.04, 0.005):
                cut(j, m, k)
    rng = np.random.default_rng(812)
    tests = [np.eye(4), swap(2, 0, 1)]
    tests.extend(rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4)) for _ in range(4))
    data = {
        "scope": "Finite local operator checks only, no asymptotic XX assertion",
        "cut": {"j": [1, 2, 3, 4, 5], "m": [0, 0.17, 0.5], "k": [0, -0.31, 0.23, 0.04, 0.005]},
        "povm_k": [0.04, 0.02, 0.01, 0.005, 0.0025],
        "povm": [povm(M) for M in tests],
        "max_operator_norm": out,
        "pass": True,
    }
    report = json.dumps(data, indent=2, allow_nan=False)
    Path(__file__).with_name("transfer.json").write_text(report+"\n", encoding="utf-8")
    print(report)

