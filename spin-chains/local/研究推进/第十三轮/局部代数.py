"""Exact local checks for fixed boundary, current direction, and the single-step proof."""
from sympy import Matrix,eye,zeros,I,sqrt,kronecker_product as k,simplify,symbols
X=Matrix([[0,1],[1,0]])
Y=Matrix([[0,-I],[I,0]])
Z=Matrix.diag(1,-1)
e=eye(2)
n=(e-Z)/2
P=(k(e,e)+sum((k(t,t) for t in (X,Y,Z)),zeros(4)))/2
h=(eye(4)-P)/2
F=k(Y,Z)-k(Z,Y)
checks=[]
def eq(name,x):
    assert x.applyfunc(simplify)==zeros(*x.shape),name
    checks.append(name)
eq('positive flux',2*I*(h*k(X,e)-k(X,e)*h)-F)
Q=2*(k(h,e)+k(e,h)+k(P,e)*k(e,h)*k(P,e))/3
G=k(F,e)+k(e,F)-k(P,e)*k(e,F)*k(P,e)
eq('three sites',Q*G*Q-G)
eq('projector',Q*Q-Q)
u=symbols('u',positive=True)
L=(u*eye(4)+P)/(1+u)
D=k(Matrix.diag(1,(1-2*u)/(1+2*u)),e)
M=L*D*L
N=k(e,n)
eq('left endpoint',N*M-M*N-(D*L-L*D)/(2*(1+u)))
def bond(W,dim,sign):
    A=k(W,e)
    p=k(eye(dim),P)
    B=p*A*p
    H=k(eye(dim),h)
    C=A*B if sign==1 else B*A
    return H*C-C*H,A-B
x,y=bond(L,2,1)
eq('doublet telescoping',x+y/(2*(1+u)))
Jz=Matrix.diag(1,0,-1)
Jp=Matrix([[0,sqrt(2),0],[0,0,sqrt(2)],[0,0,0]])
Jx,Jy=(Jp+Jp.T)/2,(Jp-Jp.T)/(2*I)
W=(eye(6)+2*(k(Jx,X)+k(Jy,Y)+k(Jz,Z)))/3
eq('triplet isometry',W.H*W-eye(6))
x,y=bond(W,3,-1)
eq('triplet telescoping',x-y/3)
p=k(eye(3),e-n)
eq('triplet boundary',((W-eye(6))/3-p*W-W*p/3)*k(Matrix([0,0,1]),e))
row=k(Matrix([[1,0]]),e)
eq('doublet boundary',row*(eye(4)/(2*(1+u))+(N*L-L*N)/(2*u))-(e+n/u)*row*L/(2*(1+u)))
# Auxiliary trace reflection identities independently in two formal parameters.
v=symbols('v',positive=True)
R=lambda x:x*eye(4)+P
D=lambda x:Matrix.diag(1,(1-2*x)/(1+2*x))
eq('reflection',R(u-v)*k(D(u),e)*R(u+v)*k(e,D(v))-k(e,D(v))*R(u+v)*k(D(u),e)*R(u-v))
a=k(P,e)*k(e,R(u))*k(P,e)
b=k(e,R(v))
d=k(R(u-v),e);s=k(R(u+v),e)
eq('permutation I',d*a*b-b*a*d)
eq('permutation II',a*s*b-b*s*a)
print('PASS',len(checks),checks)
