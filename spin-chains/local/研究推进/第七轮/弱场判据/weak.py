"""Identical tilted A, weaker endpoint fields. Finite-chain exploratory trajectories."""
from pathlib import Path
import sys,csv
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'第五轮/远区关联'))
from forward import product,sweep,profile,np

def run(den,n,rank,s,end):
    a=product(n,.5);phase=np.exp(-.5j/s);left=np.exp(-.5j/(s*den));loss=0.
    with (D/f'N{n}_D{rank}_s{s}_k{den}.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('t d mass loss X Y Z energy'.split())
        for i in range(s*end+1):
            if i:
                a[0][:,1,:]*=left
                for direct in (True,False):loss+=sweep(a,phase,rank,direct)
                a[0][:,1,:]*=left
            if i%(5*s):continue
            mass,r=profile(a)
            assert abs(mass+loss-1)<1e-8
            e=r[0,0]/den+sum(r[:,5])
            for d,(y,x,z,*_) in enumerate(r[:85]):w.writerow([i//s,d,mass,loss,2*x,-2*z,1-2*y,e])
            f.flush()
            if i%(50*s)==0:print(den,i//s,loss,e,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
