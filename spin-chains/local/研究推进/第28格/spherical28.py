"""Bound single-site entropy on a fidelity cap by cutting its sphere at fixed |z|."""
from fractions import Fraction as F
from heapq import heappop, heappush


def bound(row,e,maximize,d=28,refinements=120):
    # Call after loading the archive's interval primitives via prefix.
    from decide import sqrtb,face
    a,b=abs(1-2*F(row[f'y{d}'])),2*F(row[f'u{d}'])
    eps=F('2e-6')
    q=1-a*a
    assert 0<b<1 and q>b*b and 0<e<F(1,10)
    cl,ch=sqrtb(q-b*b)
    # Account for input uncertainty by a chordal triangle inequality in R^3.
    cmin=sqrtb(max(F(0),1-(a+eps)**2-(b+eps)**2))[0]
    cmax=sqrtb(1-max(F(0),a-eps)**2-max(F(0),b-eps)**2)[1]
    delta=sqrtb(2*eps**2+max(ch-cmin,cmax-cl)**2)[1]
    width=2*e+delta
    tau=1-width**2/2
    left,right=max(F(0),a-width),min(F(1),a+width)
    heap=[]
    def insert(l,r):
        # q*(1-x^2)-(tau-a*x)^2 = q*(1-tau^2)-(x-a*tau)^2.
        distance=max(F(0),l-a*tau,a*tau-r)
        disc=q*(1-tau*tau)-distance**2
        if disc<0:
            return
        tangent=b*sqrtb(disc)[1]
        plo,phi=tau-a*r,tau-a*l
        assert plo>0
        low=max(F(0),(cl*plo-tangent)/q)
        high=sqrtb(1-l*l)[1]
        if plo>=ch*high:
            high=min(high,(ch*phi+tangent)/q)
        high=min(F(1),high)
        assert 0<=low<=high
        score=-face(l,low)[1] if maximize else face(r,high)[0]
        heappush(heap,(score,l,r))

    # Split only the interval responsible for the current extremum. Every other
    # interval stays in the heap, so the bound remains valid at every iteration.
    insert(left,right)
    for _ in range(refinements):
        _,l,r=heappop(heap)
        middle=(l+r)/2
        insert(l,middle)
        insert(middle,r)
    return -heap[0][0] if maximize else heap[0][0]


def cap(row,e,d=28):
    return bound(row,e,False,d),bound(row,e,True,d)
