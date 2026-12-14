"""Exact finite identities underlying the two new half-line arguments."""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
from math import prod,comb
import json

def sweep(word,u,reverse):
    p={word+(0,):Q(1)}
    for i in (reversed(range(len(word))) if reverse else range(len(word))):
        new=defaultdict(Q)
        for x,mass in p.items():
            y=list(x);y[i],y[-1]=y[-1],y[i]
            new[x]+=mass*u/(1+u)
            new[tuple(y)]+=mass/(1+u)
        p=new
    return p
def positions(bits):return tuple(j for j,s in enumerate(bits) if s)
def coeff(z,pos):return prod(a**j for a,j in zip(z,pos))
def powers(M,u):return [(u+j-M)/(u+j-M+1) for j in range(1,M+1)]
def choose(u,k):return prod((u-j)/(j+1) for j in range(k))
def inverse(M):
    u=Q(M-1,2)+Q(1,8);z=powers(M,u)
    # All multilinear coefficients, via actual output subsets of each input set.
    n=M+2;total=0
    for mask in range(1<<n):
        bits=tuple(mask>>i&1 for i in range(n));pos=positions(bits);k=len(pos)
        if k>M:continue
        got=Q(0)
        for y,p in sweep(bits,u,True).items():
            h=k-y[-1]
            if h==M:continue
            got+=(-1)**y[-1]*p*coeff(z[M-1-h:M-1],positions(y[:-1]))/choose(u,h)
        want=Q(k==0)
        if k==M:want-=M/(1+u)/choose(u,M-1)*coeff(z,pos)
        assert got==want,(M,bits,got,want)
        total+=1
    return total
def kernel(M):
    u=Q(M-1,2);z=powers(M,u);q=u/(1+u);n=M+3;total=0
    # Coefficients of the forward action of B on F_M. A surviving last mark
    # exits to the infinite empty tail at n+g with mass (1-q) q**g.
    for mask in range(1<<n):
        if mask.bit_count()!=M:continue
        bits=tuple(mask>>i&1 for i in range(n));got=Q(0)
        for y,p in sweep(bits,u,False).items():
            h=coeff(z,positions(y[:-1]))
            if y[-1]:h*=z[-1]**n*(1-q)/(1-q*z[-1])
            got+=p*h
        assert got==0,(M,bits,got)
        total+=1
    return total
def cascade(k,n):
    # Pick one terminal spectrum with strictly positive entries. The finite
    # subset identities must hold conditionally, even for this artificial input.
    x=[Q(j+2,2*j+5) for j in range(n)]
    d=lambda i,j:Q(abs(i-j),i+j+1)
    a=lambda j:Q(comb(2*j,j),2*4**j)*prod(d(i,j) for i in range(k))
    pp={};obs={}
    for mask in range(1<<(n-k)):
        S=frozenset(j for j in range(k,n) if mask>>(j-k)&1)
        y=x.copy();w=Q(1)
        for j in reversed(range(k,n)):
            if j in S:
                w/=4**(j+1)
                y=[v*Q(j-i,j+i+1) for i,v in enumerate(y)]
            else:w/=2*y[j]
        pp[S]=w
        obs[S]={j:a(j)*abs(y[j]) for j in range(k,n)}
    par=var=0;total=0
    for S,w in pp.items():
        r=obs[S];N=len(S);L=sum(r.values())
        for j in r:
            if j not in S:
                assert pp[S|{j}]==w*r[j]
                total+=1
            else:assert r[j]==0
        par+=w*(-1)**N*(N+L)
        var+=w*((N-L)**2-L-sum((1-d(i,j))*r[i]*r[j] for i in r for j in r))
    assert par==var==0
    return total
if __name__=='__main__':
    out={'inverse_coefficients':{},'kernel_coefficients':{},'insertion_odds':{}}
    for M in [2,4,6,8]:
        out['inverse_coefficients'][M]=inverse(M)
        out['kernel_coefficients'][M]=kernel(M)
    for k,n in [(0,7),(1,8),(4,10)]:
        out['insertion_odds'][str((k,n))]=cascade(k,n)
    s=json.dumps(out,indent=2)
    Path(__file__).with_name('checks.json').write_text(s+'\n',encoding='utf-8')
    print(s)
