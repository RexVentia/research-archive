"""Matched step size and canonical sound-speed spread checks from raw profiles."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.ndimage import uniform_filter1d
from analyze import jack_error,stats
from simulate import ROOT,TEMPERATURE,potential,sound_speed

def matched_steps():
    directory=ROOT/'results'
    names=['N4096_r0-64_dt0.04_t2048.npz','N4096_r64-192_dt0.04_t2048.npz',
           'N4096_r0-96_dt0.02_t2048.npz']
    with np.load(directory/names[0]) as first,np.load(directory/names[1]) as second,np.load(directory/names[2]) as half:
        base=np.concatenate((first['profiles'],second['profiles'][:32]))
        smaller=half['profiles'];times=first['lags'];c=float(first['c'])
    i=np.flatnonzero(times==256)[0];j=np.flatnonzero(times==1024)[0]
    by_step=[stats(x,4096,c,times) for x in (base,smaller)]
    for metric in ('H','I'):
        alpha=[]
        delete_one=[]
        for data in by_step:
            v,leave=data[metric]
            alpha.append(np.log(v[i]/v[j])/np.log(4))
            delete_one.append(np.log(leave[:,i]/leave[:,j])/np.log(4))
        print(metric,'paired change',alpha[1]-alpha[0],'+/-',1.96*jack_error(delete_one[1]-delete_one[0]))

def broadening():
    t=8192
    with np.load(ROOT/'results'/'N65536_r400-448_dt0.04_t16384_s32.npz') as data:
        i=np.flatnonzero(data['lags']==t)[0]
        mean=data['profiles'][:,i,:].mean(axis=0,dtype=np.float64)
    T=TEMPERATURE; c=sound_speed()
    z=quad(lambda r:np.exp(-potential(r)/T),0,np.inf)[0]
    def avg(fun):
        return quad(lambda r:fun(r)*np.exp(-potential(r)/T),0,np.inf)[0]/z
    rv=avg(lambda r:r*r)
    e=avg(potential)
    cv=.5+(avg(lambda r:potential(r)**2)-e**2)/T**2
    dc=.5*c*(1/T-(avg(lambda r:r*r*potential(r))-rv*e)/(T*T*rv))
    js=round(c*t)+np.arange(-400,401)
    y=uniform_filter1d(mean[js],3)
    peak=np.argmax(y);half=y[peak]/2
    left=np.flatnonzero(y[:peak]<half)[-1]
    right=peak+np.flatnonzero(y[peak:]<half)[0]
    lo=js[left]+(half-y[left])/(y[left+1]-y[left])
    hi=js[right-1]+(half-y[right-1])/(y[right]-y[right-1])
    print('heat capacity per site',cv,'dc/dT',dc,'rms positional spread estimate',
          t*abs(dc)*T/np.sqrt(len(mean)*cv),'FWHM',hi-lo)

if __name__=='__main__':
    matched_steps()
    broadening()
