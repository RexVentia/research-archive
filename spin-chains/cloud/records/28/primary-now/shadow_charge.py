"""Exact symbolic local identities behind the finite-volume shadow charge."""
from sympy import I, eye, zeros, symbols, diag, cancel

t=symbols('t',real=True)
def reduced(a):
    return a.applyfunc(cancel)
def swap(n,j,k):
    a=zeros(2**n)
    for column in range(2**n):
        bits=list(format(column,f'0{n}b'))
        bits[j],bits[k]=bits[k],bits[j]
        row=int(''.join(bits),2)
        a[row,column]=1
    return a

one=eye(4)
p=swap(2,0,1)
n0=diag(0,0,1,1)
n1=diag(0,1,0,1)
L=p+I*t*one
Li=(p-I*t*one)/(1+t**2)
d=(1-I*t)/(1+I*t)
D=one+(d-1)*n0
Di=one+(1/d-1)*n0
c2=1/(1+t**2)
a=1/(1-t**2)
B=a*(one-p)/2+c2*n0+(a-c2)*n0*n1
X=(1-I*t)/(2*(1+t**2))*one+a*n1
assert reduced(Li*Di*B*D*L+Li/2-X)==zeros(4)
assert reduced(L*D*B*Di*Li+Li/2-X)==zeros(4)
one3=eye(8)
L1=swap(3,0,1)+I*t*one3
L2=swap(3,0,2)+I*t*one3
h=(one3-swap(3,1,2))/2
assert reduced(h*L1*L2-L1*L2*h-(L2-L1)/2)==zeros(8)
assert reduced(h*L2*L1-L2*L1*h-(L1-L2)/2)==zeros(8)
print('Verified both four-dimensional boundary identities and both eight-dimensional bulk identities over the rational-function field.')
