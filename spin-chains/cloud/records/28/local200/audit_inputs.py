from pathlib import Path
import struct
import numpy as np
import csv
from math import sqrt
P=Path(__file__).resolve().parent
def check_snapshot(path):
    with path.open('rb') as f:
        n,=struct.unpack('<i',f.read(4))
        assert n==281
        prev=1;norm=None;err=0
        for j in range(n):
            l,r=struct.unpack('<ii',f.read(8))
            assert l==prev
            a=np.frombuffer(f.read(32*l*r),np.complex128).reshape(l,2*r,order='F')
            if j==0:norm=np.linalg.norm(a)
            else:err=max(err,np.linalg.norm(a@a.conj().T-np.eye(l)))
            prev=r
        assert prev==1 and not f.read(1)
    assert 0.997<norm<1.011 and err<1e-11
    print(path.name,'sites',n,'center norm',norm,'right-canonical Gram max',err)
def check_record(path,step,steps,coarse=False):
    dt=np.dtype([('t','<i4'),('j','<i4'),('e','<f8')])
    a=np.fromfile(path,dt)
    assert np.all(np.isfinite(a['e'])) and np.all((0<=a['e'])&(a['e']<1e-6))
    rows=np.flatnonzero(a['t'][1:]!=a['t'][:-1])+1
    seq=np.split(a,rows)
    assert len(seq)==steps
    for t,b in enumerate(seq,step):
        assert np.all(b['t']==t)
        n=b.size//2
        assert n==(int(np.ceil(1.1*(t/2)))+65 if coarse else 286)
        assert np.array_equal(b['j'][:n],np.arange(n))
        assert np.array_equal(b['j'][n:],np.arange(-n,0))
    print(path.name, len(a),'max relative discarded weight',a['e'].max())
for p in 'AB':
    check_snapshot(P/(p+'s195.dat'))
    check_record(P/(p+'_verified.bin'),1,400,True)
    check_record(P/(p+'suf.bin'),15601,400)
    another=P/(p+'52suf.bin')
    if another.exists() and another.stat().st_size==2*286*320*16:check_record(another,12481,320)
