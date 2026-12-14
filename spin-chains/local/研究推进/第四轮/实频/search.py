"""Exploration only. Generalized Rayleigh quotient in a Jacobi basis."""
import csv,sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.special import roots_jacobi,eval_jacobi
from scipy.linalg import eigh
from numpy.polynomial import Polynomial as P
HERE=Path(__file__).resolve().parent
OLD=HERE.parents[1]/'第三轮'

def data():
    z=np.full((34,393),-1.)
    for folder,name in [('严格比较','nodes'),('窄窗','extra')]:
        for row in csv.DictReader((OLD/folder/(name+'.csv')).open()):
            j,i=int(row['d']),int(2*F(row['t']))
            z[j,i]=max(z[j,i],float(row['W_lower']))
    return z

def opt(y,R,a,h,k,n):
    s=np.arange(len(y))*.5/R**2
    q=a/h-1
    x,b=roots_jacobi(n+2,k,q)
    B=lambda u:np.array([eval_jacobi(i,k,q,u) for i in range(n+1)])
    m=(B(x)**2@b)/(h*2**(q+k+1))
    z=np.exp(-h*s)
    w=(1+y)*np.exp(-a*s)*(1-z)**k*.5/R**2
    w[[0,-1]]*=.5
    V=B(2*z-1)/np.sqrt(m[:,None])
    e,u=eigh((V*w)@V.T)
    t=np.cos(np.pi*(np.arange(n+1)+.5)/(n+1))
    c=P.fit((1+t)/2,(u[:,-1]/np.sqrt(m))@B(t),n).convert().coef
    return e[-1]-1,c/max(abs(c))

if __name__=='__main__':
    z=data()
    for r in range(10,17):
        y=z[r:2*r].mean(0)
        print(r,y.max(),y.argmax()/2)
        for count in [3,4,5,7,9,13,17,25,33]:
            v,a,h,k,c=max((val,a,h,k,coef) for a in [1,2,3,5,8,12,20,32] for h in [.25,.5,1,2,3] for k in range(count-1,-1,-2) for val,coef in [opt(y,r,a,h,k,(count-1-k)//2)])
            print(count,round(v,5),a,h,k,np.round(c,6))
            if v>.01:break
