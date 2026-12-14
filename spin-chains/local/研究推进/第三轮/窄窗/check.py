"""Independent high-precision node sums and exploratory tests on nine earlier trajectories."""
import csv,sys
import mpmath as mp
from band import HERE,data,samples
from zipfile import ZipFile
sys.path.insert(0,str(HERE.parents[1]/'第二轮/频率'))
from remote import groups,SOURCE
import numpy as np

def check():
    mp.mp.dps=55
    z=data()
    verified=[]
    with (HERE/'band.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==26
    for r in rows:
        R=int(r['R']);b=int(r['b']);m=mp.mpf(r['center_t'])
        g=lambda t:mp.sinc(b*(t-m)/R**2)**4
        w=samples(z,R)
        s=mp.fsum(mp.mpf(str(v))*(g(mp.mpf(j)/2)+(g(-mp.mpf(j)/2) if j else 0))
                  for j,v in enumerate(w))
        q=s*3*b/(4*R**2*mp.pi)
        assert 0<=q-mp.mpf(r['trap_plus_one_lower'])<mp.mpf('1.001e-12')
        assert q-1-mp.mpf(r['remainder_upper'])>=mp.mpf(r['lower'])-mp.mpf('1e-12')
        if b==32 and mp.mpf(r['lower'])>0:verified.append(R)
    assert verified==list(range(5,17))
    print('Checked all 26 node sums.')

def scout():
    with ZipFile(SOURCE) as z:
        allruns=list(groups(z))
    assert len(allruns)==9
    W=np.stack([np.nan_to_num(w,nan=-1) for _,w in allruns])
    # Signed times use the same W. Absent endpoints and the infinite tails cost -1.
    grid,weights=np.polynomial.legendre.leggauss(32)
    t=5*np.arange(200)[:,None]+2.5*(grid+1)
    with (HERE/'remote_band.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['R','b','worst','best','max_missing_mass'])
        for R in range(16,34):
            vals=np.minimum(W[:,:-1,R:2*R],W[:,1:,R:2*R])
            for b,m in [(22,.6*R*R),(32,.5*R*R+5)]:
                g=lambda u:np.sinc(b*(u-m)/(np.pi*R**2))**4
                mass=(g(t)+g(-t))@weights*2.5*3*b/(2*np.pi*R**2)
                out=(1+vals.mean(axis=2))@mass-1
                missing=1-(vals>-1).mean(axis=2)@mass
                wr.writerow([R,b,out.min(),out.max(),missing.max()])
                if b==32:print(R,round(out.min(),5),round(out.max(),5))
if __name__=='__main__':
    check()
    scout()
