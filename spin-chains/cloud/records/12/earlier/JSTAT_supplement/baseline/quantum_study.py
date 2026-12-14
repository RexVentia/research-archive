"""Boundary XX quench. Entropies are in nats, and t stands for J times physical time."""
from pathlib import Path
import mpmath as mp
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import betainc, betaincinv, beta, jv
from scipy.fft import dst

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
mp.mp.dps=90
M=mp.mpf
PA,PB,U=M('.1'),M('.5'),M('.09')


def h(z):
    if z<=0 or z>=1:
        return mp.mpf(0)
    return -z*mp.log(z)-(1-z)*mp.log1p(-z)


def asym(x,p,u):
    det=x*(p-u-p*p*x)
    low=2*det/(1+mp.sqrt(max(0,1-4*det)))
    return h(p*x)-h(low)


def k(p,u):
    return u-p*mp.log(p)+(p-u)*mp.log(p-u)


def crossover(p,q,u,v):
    def g(y):
        x=mp.exp(-y)
        return (asym(x,p,u)-asym(x,q,v))/x
    lo,hi=M(0),M(1)
    assert g(lo)>0
    while g(hi)>0:
        hi*=2
    for _ in range(240):
        mid=(lo+hi)/2
        if g(mid)>0:
            lo=mid
        else:
            hi=mid
    L=(lo+hi)/2
    return L,mp.exp(-L)


def quantile(x,nu):
    return .5/np.sqrt(betaincinv(nu/2,.5,float(x)))


def weights(order):
    if order==1: return {1:1.}
    if order==3: return {1:3/np.sqrt(10),3:-1/np.sqrt(10)}
    raise ValueError('supported orders are 1 and 3')


def kernel(times,ell,order):
    t=np.atleast_1d(times)
    j=np.arange(1,ell+1)[None,:]
    z=2*t[:,None]
    # U_{jm}/i^{j-1} is real for all of the odd source sites used here.
    val=np.zeros((len(t),ell))
    for m,w in weights(order).items():
        val+=w*((-1)**((m-1)//2))*(jv(j-m,z)+jv(j+m,z))
    return np.sum(val**2,axis=1)


def first_time(ell,order,x,guess,step=.125):
    stop=max(4,1.35*guess+3)
    nodes=np.arange(0,stop+step,step)
    vals=[]
    for chunk in np.array_split(nodes,max(1,int(np.ceil(len(nodes)/128)))):
        vals.extend(kernel(chunk,ell,order)-x)
    for i in range(len(vals)-1):
        if vals[i]>=0>vals[i+1]:
            return brentq(lambda t:kernel(t,ell,order)[0]-x,nodes[i],nodes[i+1],xtol=1.e-11)
    raise ArithmeticError('bracketing failed')


def finite_spectral(t,ell,order,n=640):
    single=np.zeros(n)
    for m,w in weights(order).items():
        single[m-1]=w
    k=np.pi*np.arange(1,n+1)/(n+1)
    psi=dst(np.exp(2j*t*np.cos(k))*dst(single,type=1,norm='ortho'),type=1,norm='ortho')
    return np.vdot(psi[:ell],psi[:ell]).real


def main():
    epsilons=['.04','.0325','.025','.02','.015','.012','.01','.007','.005','.003','.002','.001']
    K0=k(PA,U)-k(PB,U)
    records=[]
    for s in epsilons:
        e=M(s); K=k(PA,U)-k(PB,U+e)
        L,x=crossover(PA,PB,U,U+e)
        delta=asym(x,PA,U)
        records.append((float(e),float(K),float(L),float(x),float(delta),float(mp.log(x)+K/e),
                        quantile(x,3),quantile(x,7)))
    cols=['eps','K_eps','minus_log_x','xstar','delta_star','log_ratio_to_asymptote','T3','T7']
    df=pd.DataFrame(records,columns=cols);df.to_csv(OUT/'thresholds.csv',index=False)
    print('K0, K0/3, K0/7',*[float(v) for v in (K0,K0/3,K0/7)])
    print(df[df.eps.isin([.0325,.02,.01,.005,.002])].to_string(index=False))
    print('threshold prefactor',float(1/(PB-U)))
    print('C_nu',[(nu,2/(nu*beta(nu/2,.5))) for nu in (3,7)])
    crossrows=[]
    for p in [PA,1-PA]:
        L,x=crossover(p,PB,U,M('.1225'))
        for order in [1,3]:
            nu=2*order+1
            target=quantile(x,nu)
            for ell in [8,16,32,64,128]:
                crossrows.append((float(p),order,ell,float(x),target,first_time(ell,order,float(x),ell*target)))
    fd=pd.DataFrame(crossrows,columns=['pA','order','ell','xstar','ballistic_T','first_Jt'])
    fd.to_csv(OUT/'finite_blocks.csv',index=False)
    errs=[]
    for order in (1,3):
        for t in [0.,4.75,15.5,35.,70.,110.]:
            f=kernel(t,32,order)[0]; s=finite_spectral(t,32,order)
            errs.append((order,t,f,s,abs(f-s)))
    ed=pd.DataFrame(errs,columns=['order','Jt','bessel','finite_dst','abs_err'])
    ed.to_csv(OUT/'spectral_check.csv',index=False)
    print('independent propagation error',ed.abs_err.max())
    print(fd[fd.ell==32].to_string(index=False))
    for row in fd[fd.ell==32].itertuples():
        refined=first_time(32,row.order,row.xstar,32*row.ballistic_T,step=.03125)
        print('fine-grid bracketing',row.pA,row.order,abs(refined-row.first_Jt))
    # A static pair from Liu et al., Eq. (12), as an independent diagnostic.
    L,x=crossover(M(1)/5,M(1)/2,M(4)/25,M(1)/6)
    print('Liu published state pair: threshold',mp.nstr(x,14),'late ratio',float((M(4)/25)/(M(1)/6)))


if __name__=='__main__':
    main()
