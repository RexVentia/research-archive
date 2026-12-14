"""Equilibrium FPUT-beta momentum correlations. Run from this directory."""
import argparse
import ctypes
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.fft import rfft, irfft
from scipy.integrate import cumulative_trapezoid, quad

ROOT = Path(__file__).resolve().parent
TEMPERATURE = 0.75
LAGS = np.array([16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192])
FRAME_TIME = 8
GRID = np.linspace(-4., 4., 100001)
def potential(r):
    return .5*r*r + .25*r**4
CDF = cumulative_trapezoid(np.exp(-potential(GRID)/TEMPERATURE), GRID, initial=0)
CDF /= CDF[-1]

def sound_speed():
    den = quad(lambda x: np.exp(-potential(x)/TEMPERATURE), 0., np.inf)[0]
    var = quad(lambda x: x*x*np.exp(-potential(x)/TEMPERATURE), 0., np.inf)[0]/den
    return np.sqrt(TEMPERATURE/var)

def conditioned_stretches(rng, n):
    # Last stretch enforces closure exactly. Rejection gives the conditional Gibbs density.
    while True:
        candidates = np.interp(rng.random((8,n-1)), CDF, GRID)
        closing = -candidates.sum(axis=1)
        valid = np.flatnonzero(-TEMPERATURE*np.log(rng.random(8)) >= potential(closing))
        if len(valid):
            idx = valid[0]
            return np.r_[candidates[idx], closing[idx]]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sizes', nargs='+', type=int, default=[2048,4096,8192])
    parser.add_argument('--reps', type=int, default=96)
    parser.add_argument('--first', type=int, default=0)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--dt', type=float, default=0.04)
    parser.add_argument('--duration', type=int, default=2048)
    parser.add_argument('--frame-time', type=int, default=FRAME_TIME)
    args = parser.parse_args()
    (ROOT/'build').mkdir(exist_ok=True)
    (ROOT/'results').mkdir(exist_ok=True)
    libpath = ROOT/'build'/'verlet.so'
    temporary=libpath.with_suffix(f'.{os.getpid()}.so')
    subprocess.run(['cc','-O3','-march=native','-std=c11','-shared','-fPIC',
                    str(ROOT/'verlet.c'),'-o',str(temporary)],check=True)
    os.replace(temporary,libpath)
    lib = ctypes.CDLL(str(libpath))
    array = np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib.sample_momenta.argtypes = [ctypes.c_int,array,array,ctypes.c_double,
                                  ctypes.c_int,ctypes.c_int,array,ctypes.POINTER(ctypes.c_double)]
    lib.sample_momenta.restype = ctypes.c_int
    frame_time=args.frame_time
    stride = round(frame_time/args.dt)
    if not np.isclose(stride*args.dt,frame_time):
        raise ValueError('dt must divide the frame spacing')
    frames = 1+args.duration//frame_time
    speed = sound_speed()
    for n in args.sizes:
        # Ensure the two sound cones are well separated including their widths.
        lags = LAGS[(speed*LAGS < .43*n) & (LAGS <= args.duration//2) & (LAGS % frame_time == 0)]
        def run(rep):
            seed = np.random.SeedSequence([20261126,n,rep])
            rng = np.random.default_rng(seed)
            r = conditioned_stretches(rng,n)
            p = np.sqrt(TEMPERATURE)*rng.standard_normal(n)
            p -= p.mean()
            history = np.empty((frames,n))
            drift = ctypes.c_double()
            if lib.sample_momenta(n,r,p,args.dt,stride,frames,history,ctypes.byref(drift)):
                raise MemoryError('integrator scratch space')
            spec = rfft(history,axis=1,workers=1)
            profiles = []
            for lag in lags:
                h = lag//frame_time
                # Reversal symmetry pools the left and right sound peaks.
                power = np.einsum('ij,ij->j',spec[h:].real,spec[:-h].real)
                power += np.einsum('ij,ij->j',spec[h:].imag,spec[:-h].imag)
                power /= n*(frames-h)
                # Restore the exact uniform contribution removed by total momentum conditioning.
                power[0] = TEMPERATURE
                profiles.append(irfft(power,n=n))
            return np.array(profiles),drift.value
        tic=time.monotonic()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            items = list(pool.map(run,range(args.first,args.first+args.reps)))
        profiles,drifts=zip(*items)
        suffix='' if frame_time==FRAME_TIME else f'_s{frame_time}'
        name=f'N{n}_r{args.first}-{args.first+args.reps}_dt{args.dt:g}_t{args.duration}{suffix}.npz'
        np.savez_compressed(ROOT/'results'/name, profiles=np.asarray(profiles,dtype=np.float32),
                            drifts=drifts, lags=lags, n=n, c=speed, temp=TEMPERATURE,
                            dt=args.dt, first=args.first, duration=args.duration, frame_time=frame_time)
        print(name, 'elapsed',round(time.monotonic()-tic,1),'max relative drift',
              f'{max(drifts):.3g}','c',speed,flush=True)
if __name__=='__main__':
    main()
