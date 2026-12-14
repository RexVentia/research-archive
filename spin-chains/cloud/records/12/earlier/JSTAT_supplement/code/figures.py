"""Generate the figures and independent checks for the fixed-block theorem."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma, jv, beta, betainc
from scipy.fft import dst
import mpmath as mp
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'baseline'))
from quantum_study import asym, kernel, crossover
mpl.rcParams.update({'font.size': 9, 'font.family': 'DejaVu Sans',
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.linewidth': .75, 'lines.linewidth': 1.7,
                     'pdf.fonttype': 42, 'savefig.transparent': False})
BLUE, RED, GRAY = '#226288', '#a64928', '#444c50'


def norm_sine(r):
    return np.sqrt(np.pi/(2*beta(2*r+1.5, .5)))


def three_retention(theta, r=1):
    # Poisson's integral at j=1 and its first two derivatives give j=2,3.
    t = np.asarray(theta)
    z = 2*t
    n = r+1
    fac = 2*norm_sine(r)*gamma(r+1.5)/np.sqrt(np.pi)*t**(-n)
    j0, j1 = jv(n,z), jv(n+1,z)
    a1 = fac*j0
    a2_im = 2*fac*j1
    a3 = fac*(3*j0-(8*n+4)*j1/z)
    return a1**2+a2_im**2+a3**2


def check_tables():
    records=[]
    for r in (0,1):
        for t in (.65,2.,7.,31.,61.125):
            def amplitude(j):
                def integrand(k):
                    return 2/np.pi*norm_sine(r)*np.sin(j*k)*np.sin(k)**(2*r+1)*np.exp(2j*t*np.cos(k))
                return quad(integrand,0,np.pi,complex_func=True,epsabs=1e-13,epsrel=1e-13,limit=120)[0]
            spectral=sum(abs(amplitude(j))**2 for j in (1,2,3))
            bessel=float(three_retention(t,r))
            mirror=float(kernel(t,3,2*r+1)[0])
            assert abs(spectral-bessel)<2e-13 and abs(mirror-bessel)<2e-13
            records.append([r,t,bessel,spectral,mirror])
    with (ROOT/'data/fixed_block_crosscheck.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['r','Jt','bessel_derivatives','direct_k_integral','image_propagator']);w.writerows(records)
    with (ROOT/'data/fixed_block_envelope.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['n','phase','Jt','theta5_times_x3','asymptotic_value'])
        for n in (4,16,64,256,1024):
            for tag,ph,lim in [('lower',np.pi/2,72/(5*np.pi)),('upper',0.,36/np.pi)]:
                t=(5*np.pi/4+n*np.pi+ph)/2
                val=t**5*three_retention(t)
                w.writerow([n,tag,t,val,lim])


def clean_axes(axes):
    for ax,tag in zip(axes,('(a)','(b)')):
        ax.text(-.16,1.035,tag,transform=ax.transAxes,fontweight='bold',fontsize=10)
        ax.tick_params(direction='out',length=3,pad=3)
        ax.grid(axis='y',color='#dfe4e6',linewidth=.5,zorder=0)


def crossing_figure():
    f,axes=plt.subplots(1,2,figsize=(7.05,2.65))
    a,b=axes
    pa,pb,u=map(mp.mpf,('.1','.5','.09'))
    y=np.linspace(0,12,280)
    for eps,color in [('0.0325',RED),('0.020',BLUE)]:
        ub=u+mp.mpf(eps)
        def gap(Y):
            x=mp.exp(-mp.mpf(float(Y)))
            return float((asym(x,pa,u)-asym(x,pb,ub))/x)
        a.plot(y,[gap(v) for v in y],color=color,label=rf'$\epsilon={eps}$')
        Y,_=crossover(pa,pb,u,ub)
        a.plot([float(Y)],[0],marker='o',ms=4,color=color)
    a.axhline(0,color=GRAY,lw=.8)
    a.set(xlabel=r'Escaped fraction coordinate $\ln(1/x)$',ylabel=r'$(\Delta_A-\Delta_B)/x$  (nat)',xlim=(0,12))
    a.set_xlabel(r'Log inverse retention $\ln(1/x)$')
    a.legend(frameon=False,fontsize=8,loc='lower left')
    t=np.linspace(15,80,850)
    for order,color,label in [(1,BLUE,'Site 1'),(3,RED,'Sites 1 and 3')]:
        occ=kernel(t,32,order)
        b.semilogy(t,occ,color=color,label=label)
    x0=float(crossover(pa,pb,u,u+mp.mpf('.0325'))[1])
    b.axhline(x0,ls=':',color=GRAY,lw=1.3,label=r'Threshold $x_*$')
    b.scatter([29.3457570938,69.7038098363],[x0,x0],c=[RED,BLUE],s=19,zorder=3)
    b.set(xlabel=r'Dimensionless time $\theta$',ylabel=r'Block retention $x_{32}$',ylim=(1e-5,1.3),xlim=(15,80))
    b.legend(frameon=False,fontsize=7.7,loc='upper right')
    clean_axes(axes);f.subplots_adjust(left=.10,right=.985,bottom=.21,top=.925,wspace=.43)
    f.savefig(ROOT/'figures/crossings.pdf');plt.close(f)


def limits_figure():
    f,axes=plt.subplots(1,2,figsize=(7.05,2.65))
    a,b=axes
    s=np.geomspace(.02,.85,240)
    for r,col in [(0,BLUE),(1,RED)]:
        nu=4*r+3
        c=2/(nu*beta(nu/2,.5))
        curve=betainc(nu/2,.5,s*s)
        a.loglog(s,curve,color=col,label=rf'$r={r},\ \nu={nu}$')
        a.loglog(s,c*s**nu,':',color=GRAY,lw=1)
    a.set(xlabel=r'Normalized speed $s$',ylabel=r'Slow-velocity weight $F_r(s)$',xlim=(.02,.85))
    a.legend(frameon=False,fontsize=8)
    phase=np.linspace(0,np.pi,225)
    limit=3.6/np.pi*(10*np.cos(phase)**2+4*np.sin(phase)**2)
    for n,col,ls in [(4,RED,'--'),(64,BLUE,'-')]:
        t=(phase+n*np.pi+5*np.pi/4)/2
        b.plot(phase/np.pi,t**5*three_retention(t),color=col,ls=ls,label=rf'$n={n}$')
    b.plot(phase/np.pi,limit,color=GRAY,ls=':',label=r'$n\to\infty$')
    b.set(xlabel=r'Reduced phase $\phi_{\mathrm{red}}/\pi$',
          ylabel=r'Scaled retention $\theta^5 x_3$',xlim=(0,1),ylim=(3.6,13.0))
    b.set_xticks([0,.25,.5,.75,1]);b.legend(frameon=False,fontsize=7.7,loc='upper center',ncol=3,handlelength=1.45,columnspacing=.55)
    clean_axes(axes);f.subplots_adjust(left=.10,right=.985,bottom=.21,top=.925,wspace=.43)
    f.savefig(ROOT/'figures/limits.pdf');plt.close(f)


if __name__=='__main__':
    (ROOT/'figures').mkdir(exist_ok=True);(ROOT/'data').mkdir(exist_ok=True)
    check_tables();crossing_figure();limits_figure()
