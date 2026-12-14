"""Solve the fixed-support, fixed-threshold fastest ballistic reversal exactly as an eigenproblem."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import jv

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'


def gram(s,m):
    a=np.arcsin(s);js=np.arange(1,m+1)
    n,j=np.meshgrid(js,js,indexing='ij')
    # Integral of cos(r k) from 0 to a is a*sinc(ra/pi), including r=0.
    return (1+(-1)**(n+j)) * a/np.pi * (np.sinc((n-j)*a/np.pi)-np.sinc((n+j)*a/np.pi))


def exact_block(q,t,ell):
    j=np.arange(1,ell+1)
    amp=np.zeros(ell,complex)
    for m,weight in enumerate(q,1):
        amp+=weight*((1j)**(j-m)*jv(j-m,2*t)-(1j)**(j+m)*jv(j+m,2*t))
    return np.vdot(amp,amp).real


def main():
    choices=pd.read_csv(OUT/'thresholds.csv')
    rows=[]; packets=[]; finite=[]
    for ep in [.0325,.02,.01]:
        x=float(choices[np.isclose(choices.eps,ep)].xstar.iloc[0])
        for m in range(1,8):
            s=brentq(lambda v:np.linalg.eigvalsh(gram(v,m))[0]-x,0,1,xtol=2.e-15)
            eg,vec=eigh(gram(s,m))
            q=vec[:,0]
            if q[np.argmax(abs(q))]<0: q=-q
            js=np.arange(1,m+1);a=np.arcsin(s)
            density=lambda k:2/np.pi*abs(np.dot(q,np.sin(js*k)))**2
            F=quad(density,0,a,epsabs=2.e-15)[0]+quad(density,np.pi-a,np.pi,epsabs=2.e-15)[0]
            assert abs(F-x)<2.e-13 and np.linalg.norm(gram(s,m)@q-x*q)<1.e-13
            rows.append((ep,x,m,s,.5/s,F,abs(F-x)))
            packets.extend((ep,m,int(j),v) for j,v in zip(js,q))
            if ep==.0325 and m in (1,3,5):
                for ell in [32,128]:
                    stop=int(2+1.35*ell*.5/s)
                    last=0
                    for t in np.arange(.0625,stop,.0625):
                        if exact_block(q,t,ell)<x:
                            tc=brentq(lambda h:exact_block(q,h,ell)-x,last,t,xtol=1.e-10)
                            finite.append((ep,m,ell,tc));break
                        last=t
    pd.DataFrame(rows,columns=['eps','xstar','support','sstar','optimal_T','F_quadrature','residual']).to_csv(OUT/'optimal.csv',index=False)
    pd.DataFrame(packets,columns=['eps','support','site','amplitude']).to_csv(OUT/'optimal_packets.csv',index=False)
    pd.DataFrame(finite,columns=['eps','support','ell','first_Jt']).to_csv(OUT/'optimal_finite.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False,header=False),flush=True)
    print('finite',finite,'M=3 packet',[(j,round(v,9)) for e,m,j,v in packets if e==.0325 and m==3])


if __name__=='__main__':
    main()
