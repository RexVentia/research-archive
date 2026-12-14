from pathlib import Path
import csv,math
import numpy as np
from scipy.special import entr
D=Path(__file__).resolve().parent
tags={16:'N641_D16_s2',24:'N451_D24_s3'}
def read(path):
    with path.open() as f:yield from csv.DictReader(f)
def save(path,header,rows):
    with path.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
def h(x):
    x=np.asarray(x)
    return entr(np.clip((1+x)/2,0,1))+entr(np.clip((1-x)/2,0,1))
def C(r):return h(r[...,2])-h(np.linalg.norm(r,axis=-1))
def raw(rank,p):
    return {(int(r['t']),int(r['d'])):np.array([float(r[c]) for c in ['X','Y','Z','ZZ']]) for r in read(D/(tags[rank]+f'_p{p}.csv'))}
def weak(k):
    return {(int(r['t']),int(r['d'])):float(r['Z']) for r in read(D.parent/'弱场判据'/f'N641_D16_s2_k{k}.csv')}
def weights(times,center,d,k,n=32,width=5):
    x,w=np.polynomial.legendre.leggauss(n)
    a=k/(8*d*d)
    return width*.5*a/(151*np.pi/315)*(np.sinc((np.asarray(times)[:,None]+.5*width*x-center)*a/np.pi)**8@w)
def runs(x):
    ans=[]
    for j in sorted(x):
        if ans and ans[-1][-1]+1==j:ans[-1].append(j)
        else:ans.append([j])
    return [(g[0],g[-1]) for g in ans]
