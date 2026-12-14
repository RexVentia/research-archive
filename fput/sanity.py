"""Independent small-system and statistical checks for the FPUT analysis."""
import ctypes
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import numpy as np
from scipy.integrate import solve_ivp
from simulate import ROOT
from analyze import stats

def main():
    rng=np.random.default_rng(712)
    n=12
    r0=rng.normal(0,.42,n); r0-=r0.mean()
    p0=rng.normal(0,.55,n); p0-=p0.mean()
    def equations(t,y):
        r,p=np.split(y,2)
        force=r*(1+r*r)
        return np.r_[np.roll(p,-1)-p, force-np.roll(force,1)]
    reference=solve_ivp(equations,(0,8),np.r_[r0,p0],t_eval=np.arange(9),
                        method='DOP853',rtol=2.e-13,atol=1.e-14)
    with TemporaryDirectory() as tmp:
        out=Path(tmp)/'integrator.so'
        subprocess.run(['cc','-O3','-fPIC','-shared',str(ROOT/'verlet.c'),'-o',str(out)],check=True)
        lib=ctypes.CDLL(str(out))
        array=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        lib.sample_momenta.argtypes=[ctypes.c_int,array,array,ctypes.c_double,ctypes.c_int,
                                    ctypes.c_int,array,ctypes.POINTER(ctypes.c_double)]
        for step in (.04,.02,.01):
            p=p0.copy();r=r0.copy();hist=np.empty((9,n));drift=ctypes.c_double()
            assert lib.sample_momenta(n,r,p,step,round(1/step),9,hist,ctypes.byref(drift))==0
            error=np.max(abs(hist-reference.y[n:].T))
            print(f'dt={step:.2f} max momentum error={error:.9g} total momentum residual={abs(p.sum()):.3g} stretch residual={abs(r.sum()):.3g}')
    profiles=rng.normal(size=(9,2,256))
    power=stats(profiles,256,1.2,np.array([16,24]))['I'][0]
    explicit=sum((a*b).sum(axis=1) for i,a in enumerate(profiles)
                 for j,b in enumerate(profiles) if i!=j)/(len(profiles)*(len(profiles)-1))
    print('U statistic explicit pair-sum residual',np.max(abs(power-explicit)))

if __name__=='__main__': main()
