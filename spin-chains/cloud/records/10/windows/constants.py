"""Location-independent estimates for the field site in the fixed-tilt XXX quench."""
import csv
import math
from pathlib import Path
from scipy.optimize import brentq

def h(p):
    if p == 0 or p == 1:
        return 0.
    return -p*math.log(p)-(1-p)*math.log1p(-p)

def field_bound(p, field_bonds):
    C=1+(math.sqrt(2)+math.sqrt(field_bonds))/2
    cohsq=lambda x:(p-x)*(1-p+x)
    x_star=brentq(lambda x:C*math.sqrt(x)-cohsq(x),0,p,xtol=1.e-15)
    f=lambda z:h(2*z/(1+math.sqrt(1-4*z)))
    x_ent=brentq(lambda x:f(C*math.sqrt(x))-h(p-x),0,min(p,(.25/C)**2),xtol=1.e-15)
    return p,field_bonds,x_star,cohsq(x_star),p*(1-p)-cohsq(x_star),x_ent,h(p-x_ent),h(p)-h(p-x_ent)
with (Path(__file__).parent/'constants.csv').open('w',newline='') as out:
    rows=csv.writer(out)
    rows.writerow(['p','field_bonds','X_squared_coherence_opt','mean_squared_coherence_upper','loss_in_mean_squared_coherence','X_asymmetry_opt','mean_asymmetry_upper','loss_in_mean_asymmetry_nats'])
    for p in (.25,.5):
        for bonds in (1,2):
            result=field_bound(p,bonds)
            rows.writerow(result)
            print(result)
def depletion_root(p,k):
    m=k+1
    D=math.sqrt(p)+k*math.sqrt(p*(1-p)/2)
    M=D+3*math.sqrt(p)+k/2
    C=D+math.sqrt(p)+k/2
    def g(x):
        return k*x/2 + k*(1+2*math.sqrt(m))*math.sqrt(x)/2 + C*M**(1/3)*x**(1/3) -k*p*(1-p)/2
    return brentq(g,0,p,xtol=1e-17)

with (Path(__file__).parent/'depletion.csv').open('w', newline='') as out:
    rows=csv.writer(out)
    rows.writerow(['p','field_bonds','long_window_mean_depletion_lower'])
    for p in (.25,.5):
        for k in (1,2):
            root=depletion_root(p,k)
            print('depletion',p,k,root)
            rows.writerow([p,k,root])
