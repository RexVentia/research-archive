"""Certify a 0.71 spherical Lipschitz bound on the qubit relative entropy of coherence."""
from fractions import Fraction as F
import math
S=10**15
def ceil(a):return -((-a.numerator)//a.denominator)
def main():
    h=F(1,100); coarse=600
    # One-step exp(h) with a rigorous positive Taylor remainder.
    term=F(1)
    tot=F(1)
    for n in range(1,11):
        term*=h/n;tot+=term
    rem=term*h/11/(1-h/12)
    dlo=int(tot*S); dhi=ceil((tot+rem)*S)
    el=eh=S
    cosh=[];tanh=[]
    for i in range(coarse+1):
        low,high=F(el,S),F(eh,S)
        cosh.append(((low+1/high)/2,(high+1/low)/2))
        tanh.append(((low**2-1)/(low**2+1),(high**2-1)/(high**2+1)))
        el=el*dlo//S
        eh=(eh*dhi+S-1)//S
    upper=[];one=[];two=[]
    for i in range(coarse):
        lo,hi=F(i,100),F(i+1,100)
        upper.append(ceil(S*(hi/cosh[i][0])**2))
        one.append(int(S*2*lo*tanh[i][0]))
        two.append(int(S*lo/(cosh[i+1][1]**2*tanh[i+1][1])))
    M=max(upper[i]+upper[j]-one[i]*two[j]//S for j in range(coarse) for i in range(j+1))
    tail=F(1,2)+(F(6)/(1+F(6**2,math.factorial(2))+F(6**4,math.factorial(4))+F(6**6,math.factorial(6))))**2
    assert max(F(M,S),tail) < F(71,100)**2
    print(M,'/',S, 'upper inside grid; tail',tail,'globally < 0.71^2')
if __name__=='__main__':main()
