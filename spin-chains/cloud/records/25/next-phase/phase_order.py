"""Outward rational check for a common phase-damping readout."""
from fractions import Fraction as F
from pathlib import Path
import csv
import sys

archive = Path(sys.argv[1]) if len(sys.argv) == 2 else Path('next-certs')
sys.path.insert(0, str(archive / 'shortpaper-d15'))
from decide import radius

def up(x, scale=10**9):
    return F(-((-x*scale).__floor__()), scale)
def down(x, scale=10**9):
    return -up(-x,scale)
def weight(z):
    assert 0 <= z < 1
    length=100
    s=sum(z**(2*k)/F(2*k+1) for k in range(length))
    rest=z**(2*length)/(F(2*length+1)*(1-z*z))
    return 2*s, 2*(s+rest)
def bounds(row,d):
    e=up(radius(row,72,144)+F(1,10**6))
    z=abs(1-2*F(row[f'y{d}']))
    coh=F(row[f'u{d}'])
    zl=max(0,down(z-2*e));zh=min(1,up(z+2*e));assert zh<1
    ul=max(0,down(coh-e))**2;uh=min(F(1,2),up(coh+e))**2
    vl=(1-zh**2)/4;vh=(1-zl**2)/4
    return {'w':(ul/vh,uh/vl),'Q':(ul*weight(zl)[0],uh*weight(zh)[1]),'D':(vl-uh,vh-ul),'u':(ul,uh),'e':e}
data=[]
for p in (2,1):
    with (archive/'next-shell'/f'run_{p}_72_144_36.csv').open() as f:
        data.append({F(row['t']):row for row in csv.DictReader(f)})
print('site,theta,upper_m,lower_QB_minus_QA,lower_wB_minus_wA,radius_A,radius_B')
for d,t in [(0,F('6.5')),(1,F(18)),(1,F('27.5'))]:
    a,b=[bounds(series[t],d) for series in data]
    print(d,t,float(up(a['D'][1]+b['u'][1]-F(1,4))),float(down(b['Q'][0]-a['Q'][1])),float(down(b['w'][0]-a['w'][1])),float(a['e']),float(b['e']),sep=',')
