"""Trajectory-level U-statistic and delete-one-trajectory jackknife."""
import csv
from pathlib import Path
import numpy as np
from scipy.ndimage import uniform_filter1d
from simulate import ROOT, sound_speed

def stats(profiles,n,speed,lags):
    profiles=np.asarray(profiles,dtype=np.float64)
    m,nt,_=profiles.shape
    total=profiles.sum(axis=0)
    diag=np.einsum('atj,atj->at',profiles,profiles)
    pair_sum=np.einsum('tj,tj->t',total,total)-diag.sum(axis=0)
    power=pair_sum/(m*(m-1))
    cross=np.einsum('atj,tj->at',profiles,total)-diag
    power_j=(pair_sum[None,:]-2*cross)/((m-1)*(m-2))
    peak=np.empty(nt)
    peak_j=np.empty((m,nt))
    for col,t in enumerate(lags):
        margin=max(8,int(np.ceil(2.5*t**.4)))
        loc=round(speed*t)
        left,right=loc-margin,loc+margin
        # Three-point-averaged peak; symmetrical left/right by construction.
        smooth=uniform_filter1d(profiles[:,col,left-1:right+2],3,axis=1)[:,1:-1]
        s=smooth.sum(axis=0)
        peak[col]=s.max()/m
        peak_j[:,col]=(s-smooth).max(axis=1)/(m-1)
    return {'H':(peak,peak_j),'I':(power,power_j)}

def jack_error(rep):
    return np.sqrt((len(rep)-1)*np.mean((rep-rep.mean(axis=0))**2,axis=0))

def make_stats(paths, jackknife_rows=None):
    files=[np.load(path) for path in paths]
    n=int(files[0]['n'])
    ts=files[0]['lags']
    dt=files[0]['dt'].item()
    profiles=np.concatenate([f['profiles'] for f in files],axis=0)
    m=len(profiles)
    if m<3:
        raise ValueError("At least three independent trajectories are needed for delete-one errors.")
    ids=[int(f['first'])+j for f in files for j in range(len(f['drifts']))]
    if len(ids)!=len(set(ids)):
        raise ValueError("Overlapping trajectory indices in one parameter group. Use disjoint seed ranges.")
    speed=float(files[0]['c'])
    duration=int(files[0]['duration'])
    out=stats(profiles,n,speed,ts)
    if n==32768 and duration==8192 and np.isclose(dt,.04):
        mean=profiles.mean(axis=0,dtype=np.float64)
        with (ROOT/'results'/'sound_profiles.csv').open('w',newline='') as f:
            writer=csv.writer(f)
            writer.writerow(['lag','j_minus_c_times_t','Cpp'])
            for t in (128,512,2048):
                it=np.flatnonzero(ts==t)[0]
                pos=round(speed*t)+np.arange(-118,119)
                writer.writerows(zip([t]*len(pos),pos-speed*t,mean[it,pos]))
    records=[]
    if jackknife_rows is not None:
        for metric,(_,leaves) in out.items():
            for ident,series in zip(ids,leaves):
                jackknife_rows.extend((n,dt,duration,ident,int(t),metric,float(x)) for t,x in zip(ts,series))
    for metric,(values,leaves) in out.items():
        for i,t in enumerate(ts):
            for multiple in (1,2,4):
                j=np.flatnonzero(ts==t*multiple)
                if not len(j):
                    continue
                if multiple==1:
                    val=values[i]
                    jk=leaves[:,i]
                else:
                    val=np.log(values[i]/values[j[0]])/np.log(multiple)
                    jk=np.log(leaves[:,i]/leaves[:,j[0]])/np.log(multiple)
                records.append({'N':n,'dt':dt,'M':m,'duration':int(files[0]['duration']),'metric':metric,'t0':t,
                                't1':multiple*t,'estimate':val,'se':jack_error(jk)})
    return records

def all_groups():
    groups={}
    for f in sorted((ROOT/'results').glob('N*.npz')):
        with np.load(f) as data:
            key=(int(data['n']),float(data['dt']),float(data['duration']))
        groups.setdefault(key,[]).append(f)
    rows=[]
    runs=[]
    jackknife_rows=[]
    for key,files in sorted(groups.items()):
        for f in files:
            with np.load(f) as data:
                first=int(data['first'])
                runs.append({'N':int(data['n']),'first_seed_index':first,
                             'independent_trajectories':len(data['drifts']),
                             'dt':float(data['dt']),'duration':int(data['duration']),
                             'frame_interval':int(data['frame_time']) if 'frame_time' in data else 8,
                             'max_relative_energy_excursion_at_samples':max(data['drifts'])})
        result=make_stats(files,jackknife_rows)
        rows.extend(result)
        for r in result:
            if (r['t0'],r['t1']) in [(128,512),(256,1024),(512,2048),(1024,4096)]:
                print(f"N{r['N']} dt={r['dt']} M={r['M']} {r['metric']} {r['t0']}-{r['t1']} {r['estimate']:.4f} +/- {1.96*r['se']:.4f}",flush=True)
    with (ROOT/'results'/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    with (ROOT/'results'/'runs.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=runs[0])
        writer.writeheader()
        writer.writerows(runs)
    with (ROOT/'results'/'jackknife_metrics.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['N','dt','duration','omitted_seed_index','lag','metric','leave_one_value'])
        writer.writerows(jackknife_rows)
    return rows
if __name__=='__main__':
    all_groups()
