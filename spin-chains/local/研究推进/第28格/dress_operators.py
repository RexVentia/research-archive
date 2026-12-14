"""守恒荷旋转后的局部观测量。直接运行本文件可复核两个有理数上界。

沿用 charge.py 的物理归一化 Q=C−D。原档 matrices 返回 8Q，这里
charge 返回 64Q。若参考真态 φ=exp(+iαQ)ψ，则原态 ψ 上 O 的期望
等于 φ 上 exp(+iαQ) O exp(−iαQ) 的期望。一阶项为 +α i[Q,O]。
二阶积分余项的算符范数至多为 α² ||[Q,[Q,O]]|| / 2，因为积分中
的双对易子只经过幺正共轭。同理，N=n₀+n₁ 的期望变化至多 |α| ||[Q,N]||。

第 28 至 30 格的双对易子仅涉及左右各六格，参与的 Q 项只含交换算符。
对共同自旋旋转取共轭，可将任意单位方向的 Pauli 算符化到 Z。因此
下方的 Z 界也控制 Bloch 向量误差在任意单位方向的投影，从而控制欧氏范数。

核验时按激发数分块。双对易子为实对称阵，分别控制正负两个方向。
边界项 B=[Q,N] 为实反对称阵，控制 −B² 的上谱端后开方。每次都用
整数 Gram 矩阵加余项逐行绝对值和验证谱界。浮点 Cholesky 只选取候选因子。
"""
from fractions import Fraction as F
from functools import cache


# A key (a,b) denotes X^a Z^b, site zero in the least significant bit.
# Product signs are real in this convention. All polynomials use integers.
def add(out, poly, factor=1):
    for key, value in poly.items():
        total = out.get(key, 0) + factor*value
        if total:
            out[key] = total
        else:
            out.pop(key, None)


def product(left, right, comm=False):
    out = {}
    for (x,z), c in left.items():
        for (a,b), d in right.items():
            sign = (-1)**((z & a).bit_count() % 2)
            if comm:
                sign -= (-1)**((x & b).bit_count() % 2)
            if sign:
                add(out, {(x ^ a, z ^ b): sign*c*d})
    return out


def bracket(left, right):
    return product(left, right, comm=True)


@cache
def charge(n):
    """64 Q, with inputs 4f and 4h, f=n0 and h=(I-SWAP)/2."""
    field = {(0,0): 2, (0,1): -2}
    terms = [field]
    for j in range(n-1):
        mask = 3 << j
        terms.append({(0,0): 1, (mask,0): -1, (mask,mask): 1, (0,mask): -1})
    terms.append({})
    q = {}
    for j in range(n-1):
        a,b,c = terms[j:j+3]
        ab = bracket(a,b)
        add(q, bracket(a,ab), -1)
        add(q, bracket(b,ab), -2)
        add(q, bracket(c,ab), -2)
    # Subtract 64 D, D=-3(f+h0)/2+6 f h0 f.
    add(q, field, 24)
    add(q, terms[1], 24)
    add(q, product(product(field, terms[1]), field), -6)
    return q


def first(d, axis):
    """i[Q,axis_d] as {(first site, 'IXYZ' word): real Fraction}.

    Words run in increasing site order. Y=[[0,-i],[i,0]].
    """
    if not 0 <= d < 114 or axis not in ('X','Y','Z'):
        raise ValueError((d,axis))
    bit = 1 << d
    key = (bit if axis != 'Z' else 0, bit if axis != 'X' else 0)
    out = {}
    for (x,z), coeff in bracket(charge(114), {key:1}).items():
        # Y=iXZ on input and XZ=-iY on output.
        power = (1 + int(axis == 'Y') - (x & z).bit_count()) % 4
        assert power in (0,2)
        mask = x | z
        start = (mask & -mask).bit_length()-1
        word = ''.join('IXZY'[((x >> j) & 1) + 2*((z >> j) & 1)]
                       for j in range(start,mask.bit_length()))
        out[start,word] = F(coeff if power == 0 else -coeff,64)
    return out


def second_bound():
    """Norm of [Q,[Q,O]] is bounded by this for any unit Bloch axis at d=28..30."""
    return F(1169,100)


def edge_bound():
    """Norm bound for [Q,n0+n1]. Run this file to verify both constants."""
    return F(711,500)


def blocks(poly, scale, n):
    """Exact real matrices divided by a common denominator, split by Hamming weight."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from math import gcd

    assert max((x|z).bit_length() for x,z in poly) <= n
    assert sum(map(abs,poly.values())) < 2**60
    divisor = gcd(scale,*poly.values())
    states = np.arange(1 << n,dtype=np.int64)
    weight = np.array([int(i).bit_count() for i in states],dtype=np.int64)
    sign = 1 - 2*(weight % 2)
    diagonals = {}
    for (x,z), value in poly.items():
        diagonals[x] = diagonals.get(x,0) + (value//divisor)*sign[states & z]
    rows = np.concatenate([states ^ x for x in diagonals])
    cols = np.tile(states,len(diagonals))
    data = np.concatenate(list(diagonals.values()))
    assert np.all((weight[rows] == weight[cols]) | (data == 0))
    matrix = coo_matrix((data,(rows,cols)),shape=(len(states),)*2).tocsr()
    matrix.eliminate_zeros()
    for k in range(n+1):
        selected = np.where(weight == k)[0]
        yield matrix[selected][:,selected], scale//divisor


def gram_bound(matrix, denominator, target):
    """Prove matrix <= target * denominator * I using an integer Gram witness.

    For m=floor((target-.001)*denominator*s^2), choose an integer L
    resembling chol(m I - s^2 matrix). Check the residual E EXACTLY.
    Since s^2 matrix = m I - LL^T + E, a row-sum bound on E suffices.
    Floating point only proposes L. The int64 checks bound all partial sums.
    """
    import numpy as np
    from scipy.sparse import csr_matrix, eye

    n = matrix.shape[0]
    s = 2**24
    m = int((target-F(1,1000))*denominator*s*s)
    assert 0 < m < 2**60 and int(abs(matrix).max())*s*s < 2**60
    assert (matrix-matrix.T).nnz == 0
    base = m*eye(n,dtype=np.int64,format='csr') - (s*s)*matrix
    sample = np.rint(np.linalg.cholesky(base.toarray()))
    assert np.max(np.abs(sample)) < 2**30
    lower = csr_matrix(sample.astype(np.int64))
    # For a dot product bound one factor by its largest entry, the other by its row sum.
    assert n < 2**16
    assert int(abs(lower).max())*int(abs(lower).sum(axis=1).max()) < 2**62
    residual = base-lower@lower.T
    # The diagonal is much larger than off-diagonal entries. Separate it
    # before using a uniform entry bound to certify the row sums.
    diagonal = abs(residual.diagonal())
    residual.setdiag(0)
    assert int(diagonal.max())+n*int(abs(residual).max()) < 2**63
    error = int((diagonal+np.asarray(abs(residual).sum(axis=1)).ravel()).max())
    assert m+error <= target*denominator*s*s


def verify():
    """Verify local supports, norms and the shared arbitrary-axis bound.

    A summand of C spans at most four consecutive sites. Twice commuting
    grows support by at most six sites to either side. For d=28..30 all
    participating terms contain only swaps and commute with global SU(2).
    Thus every unit-axis component is unitarily equivalent to Z, and the
    same Taylor bound controls the Euclidean error of the Bloch vector.
    """
    if not __debug__:
        raise RuntimeError('Run without -O to check the inequalities')
    q = charge(114)
    edge = bracket(q,{(0,1):-1,(0,2):-1})  # 128 [Q,n0+n1]
    for matrix, den in blocks(edge,128,5):
        assert (matrix+matrix.T).nnz == 0
        assert int(abs(matrix).max()) < 100
        gram_bound(-matrix@matrix,den**2,edge_bound()**2)
    print('edge norm <=',edge_bound(),flush=True)
    reference = None
    for d in (28,29,30):
        for axis in 'XYZ':
            words = first(d,axis)
            assert len(words) == 40 and sum(map(abs,words.values())) == 10
        double = bracket(q,bracket(q,{(0,1<<d):1}))
        shift = d-6
        assert all((x|z) % (1<<shift) == 0 for x,z in double)
        local = {(x>>shift,z>>shift):v for (x,z),v in double.items()}
        if reference is None:
            reference = local
        assert local == reference
    for matrix, den in blocks(reference,4096,13):
        gram_bound(matrix,den,second_bound())
        gram_bound(-matrix,den,second_bound())
    print('double commutator norm <=',second_bound())


if __name__ == '__main__':
    verify()
