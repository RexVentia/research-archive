"""Reproduce the N=431 D=24 A trajectory with pair and block Z measurements."""
import csv,sys,time,math
from pathlib import Path
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parent
P=D.parents[1]/'第五轮'
sys.path.insert(0,str(P/'单键'))
from measure import transform
from forward import product,sweep,np,step,ident

def take(a,t,loss,w,blocks):
    mass=np.linalg.norm(a[0])**2
    assert abs(mass+loss-1)<2e-8
    L=[np.eye(1)/mass]
    top=math.ceil(2.35*math.sqrt(t))+1
    for j in range(top+1):
        m=transform(L[-1],a[j]);L.append(m[0])
        r=[np.trace(x).real for x in m[1:]]
        G=[np.trace(y).real for x in m[1:] for y in transform(x,a[j+1])[1:]]
        w.writerow([t,j,mass,loss,*r,*G])
    # Joint table for Z_d and number of negatives on both sides of d.
    if t%25:return
    for d in range(math.ceil(1.15*math.sqrt(t)),math.floor(1.9*math.sqrt(t))+1):
        for radius in (2,4,8):
            if d<radius:continue
            q={(None,0):L[d-radius]}
            for j in range(d-radius,d+radius+1):
                v=a[j];u={}
                for (s,k),x in q.items():
                    for bit in (0,1):
                        z=(bit,k) if j==d else (s,k+bit)
                        u[z]=u.get(z,0)+step(x,v,bit)
                q=u
            tab={k:np.trace(x).real for k,x in q.items()}
            assert abs(sum(tab.values())-1)<1e-8 and min(tab.values())>-1e-12
            for k,v in tab.items():blocks.writerow([t,d,radius,*k,v])

def main():
    n,rank,s=431,24,3
    a=product(n,.5);phase=np.exp(-.5j/s);loss=0.
    start=time.monotonic()
    with (D/'pairs.csv').open('w',newline='') as f,(D/'blocks.csv').open('w',newline='') as g:
        w,v=csv.writer(f),csv.writer(g)
        w.writerow('t d mass loss X Y Z XX XY XZ YX YY YZ ZX ZY ZZ'.split())
        v.writerow('t d radius negative neighbors probability'.split())
        for i in range(1,325*s+1):
            a[0][:,1,:]*=phase
            for direct in (True,False):loss+=sweep(a,phase,rank,direct)
            a[0][:,1,:]*=phase
            if i%(5*s)==0 and i//s>=25:
                take(a,i//s,loss,w,v);f.flush();g.flush()
                if i%(25*s)==0:print(i//s,loss,round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':main()
