"""Interval proof for three-site filtered reference states at 134 and 135.

Only archive matrices and the candidate rational filters are taken from files.
The nonlinear objective and all observables are evaluated by outward arithmetic.
"""
import csv,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from mpmath import iv
here=Path(__file__).resolve().parent
inputs=json.loads((here/'source_extract.json').read_text())
from math import floor,ceil
iv.dps=40

def nn(x):
 y=F(x);return iv.mpf(y.numerator)/y.denominator

def tr(x):return sum(x[j,j] for j in range(x.rows)).real

def pack(x):
 # Every displayed decimal is widened by more than one binary64 ulp.
 return [(floor(float(x.a)*1e9)-1)/1e9,(ceil(float(x.b)*1e9)+1)/1e9]

def matrix(real,imag,scale,pad=0):
 radius=nn(pad)*iv.mpf([-1,1]);return iv.matrix([[iv.mpc(nn(F(a,scale))+radius,nn(F(b,scale))+radius) for a,b in zip(l,r)]for l,r in zip(real,imag)])

def integer_matrix(x):return iv.matrix([[iv.mpc(nn(int(q.real)),nn(int(q.imag))) for q in line]for line in x])

def root2(v):return iv.sqrt(sum(x*x for x in v))

def atanh(x):return iv.log((1+x)/(1-x))/2

def H(x):
 a=(1+x)/2;b=(1-x)/2;return -a*iv.log(a)-b*iv.log(b)

def kron(*a):
 ans=a[0]
 for x in a[1:]:ans=np.kron(ans,x)
 return ans
ops=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
I=np.eye(2,dtype=int)
S=[[integer_matrix(kron(*[x if k==j else I for k in range(3)])) for x in ops]for j in range(3)]
IH=iv.eye(8);h=[(IH-sum((x*y for x,y in zip(S[j],S[j+1])),iv.zeros(8)))/4 for j in (0,1)]
dot=[iv.j*((h[0]+h[1])*x-x*(h[0]+h[1])) for x in S[1]]
charge=sum((S[j][2] for j in range(3)),iv.zeros(8))/3

def acceleration():
 # 4 K on the commutator's five sites is unnecessary. Work with B=2K.
 I5=np.eye(32,dtype=object)
 def swap(i,j):return i^((3<<j)*(((i>>j)^(i>>(j+1)))&1))
 B=sum(I5-I5[[swap(i,j) for i in range(32)]] for j in range(4));Z=np.diag([1-2*((i>>2)&1) for i in range(32)]).astype(object)
 comm=B@Z-Z@B;A=comm@B-B@comm;m=64
 k=int(abs(np.linalg.matrix_power(A,m)).sum(axis=1).max());assert k<=11**m
 return nn(F(11,4))

def read(seed):
 t,p=seed['t'],seed['p'];typ=seed['source'];z=inputs['blocks'][f'{t}_{p}'];assert z['source']==typ
 rho=matrix(z['rho']['re'],z['rho']['im'],10**13,F(1,10**7));T=matrix(seed['re'],seed['im'],10**9);E=F(z['radius']);metrics={}
 for label,U in [('center',IH),('filtered',T)]:
  a=U*rho*U;normal=tr(a);a/=normal;v=[tr(a*x) for x in S[1]];vd=[tr(a*x) for x in dot];r=root2(v);z0=v[2];g=[atanh(r)*x/r for x in v];g[2]-=atanh(z0);m=U-IH
  # 1-F^2 = [tr(rho M^2)-tr(rho M)^2]/tr(rho (I+M)^2) exactly.
  # Using the certified physical trace 1 suppresses cancellation for U near I.
  mmean=tr(rho*m);variance=tr(rho*(m*m))-mmean*mmean
  edist=iv.sqrt(variance/(1+2*mmean+tr(rho*(m*m)))) if label=='filtered' else nn(0)
  assert edist<nn(E)
  metrics[label]=dict(coh=H(z0)-H(r),slope=sum(x*y for x,y in zip(g,vd)),speed=root2(vd),radius=r,gnorm=root2(g),distance=edist,bond=[tr(a*x) for x in h],current=vd,charge=tr(a*charge))
 a,b=metrics['center'],metrics['filtered'];diff=[abs(x-y) for x,y in zip(a['bond']+a['current']+[a['charge']],b['bond']+b['current']+[b['charge']])];assert all(q<nn(F(1,10000)) for q in diff)
 return E,metrics,max(q.b for q in diff)

def dynamics(p):
 # The state-dependent split error is valid on the physical uniform-state orbit.
 # Recover a general center-to-center estimate by adding the operator-norm split
 # error times the reference's known Euclidean distance to that orbit.
 data=inputs['flows'][str(p)];u=F(1,24);start,stop=F(134),F(135)
 rows=[[F(q) for q in row] for row in data['node_rows']]
 assert data['source']==('ext130' if p==2 else 'new')
 assert len(rows)==(25 if p==2 else 5) and rows[0][0]==start and rows[-1][0]==stop
 assert all(b[0]-a[0]==(u if p==2 else F(1,4)) for a,b in zip(rows,rows[1:]))
 radii=[r[1] for r in rows];epre=min(radii);emax=max(radii);assert emax<F(6,100)
 ee=lambda r:r[2]+r[3]
 assert all(ee(r)>=ee(rows[0]) for r in rows)
 tensor=ee(rows[-1])-ee(rows[0])+F(2,10**6)
 coeff={int(k):F(v) for k,v in inputs['operator_coefficients'].items()}
 op=sum(coeff[k]*u**k/(k+1) for k in range(2,8))+F(253,100)*114*(4*u)**8/(9*(1-4*u))
 split=F(data['one_unit_state_specific_split'])
 whole=(tensor+split+op*emax)/(1-emax)
 return epre,whole

def main():
 M=acceleration();blocks={};out=[];trajectory=[];diagnostics=[]
 for seed in json.loads((here/'filters.json').read_text()):
  t,p=seed['t'],seed['p'];E,m,close=read(seed);blocks[t,p]=m
  df=m['filtered']['distance'];diagnostics.append([t,p,seed['source'],pack(nn(E))[1],pack(df)[1],pack(close)[1],*[pack(m['filtered'][k])[1] for k in ('speed','radius','gnorm')]])
  if t==135:
   epre,extra=dynamics(p);assert df+nn(extra)<nn(epre);trajectory.append([p,pack(nn(epre))[0],pack(nn(extra))[1],pack(nn(epre)-df-nn(extra))[0]])
 for t in (134,135):
  for label,goal in [('center',-1),('filtered',1)]:
   a,b=(blocks[t,p][label] for p in (2,1));G=a['coh']-b['coh'];der=a['slope']-b['slope'];hw=nn(F(1,30) if t==134 else F(1,24));error=abs(der)*hw
   for q in (a,b):
    d=hw*q['speed']+M*hw**2/2;r=q['radius']+d;assert r<nn(1);error+=q['gnorm']*M*hw**2/2+d**2/(2*(1-r*r))
   win=G+iv.mpf([-1,1])*error;assert (win<nn(0) if goal==-1 else win>nn(0)),(t,label,win)
   out.append([t,label,*pack(G),*pack(der),'1/30' if t==134 else '1/24',*pack(win)]);
 def save(name,head,rows):
  with (here/name).open('w',newline='') as f:
   w=csv.writer(f);w.writerow(head);w.writerows(rows)
  for row in rows:print(name,row,flush=True)
 save('flux_witness.csv',['theta','candidate','G_lo','G_hi','Gprime_lo','Gprime_hi','halfwidth','window_G_lo','window_G_hi'],out)
 save('flux_diagnostics.csv',['theta','pnum','source','archived_radius','filter_distance_hi','exchange_charge_velocity_change_hi','speed_hi','r_hi','gradient_norm_hi'],diagnostics)
 save('flow_compatibility.csv',['pnum','global_radius_at_134','one_unit_forward_error_hi','unused_margin_lo'],trajectory)
if __name__=='__main__':main()
