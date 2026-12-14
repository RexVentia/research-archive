"""Planning estimate only. Assumes approximate stationarity over short lags."""
import csv
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
SCREEN = HERE.parent/"续算"


def rows(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


def state(p,times):
    raw = {F(r["t"]):r for r in rows(SCREEN/f"screen_{p}.csv")}
    points = [(1-2*float(raw[t]["y29"]),2*float(raw[t]["u29"])) for t in times]
    z,b = np.array(points).T
    r = np.hypot(z,b)
    c = np.sqrt(1-r*r)
    def entropy(x):
        return np.log(2)-((1+x)*np.log1p(x)+(1-x)*np.log1p(-x))/2
    gap = (1 if p==2 else -1)*(entropy(z)-entropy(r))
    gz = np.arctanh(r)*z/r-np.arctanh(z)
    gb = np.arctanh(r)*b/r
    mean = gz*z+gb*b
    length = np.hypot(gz,gb)
    sigma = np.sqrt(length**2-mean**2)
    quadratic = ((np.abs(z)+z*z)*np.arctanh(z)/z+c*np.arctanh(r)/r*(1+c)
                 if p==2 else length+mean)
    corr = [(0,1)]+[(float(v["t"])-135,float(v["correlation"]))
                    for v in rows(HERE/"time_correlation.csv") if int(v["p"])==p]
    lag = np.abs(times[:,None]-times[None,:])
    gram = np.outer(sigma,sigma)*np.interp(lag,*np.array(corr).T)
    assert min(np.linalg.eigvalsh(gram)) > 0
    initial,rate = {2:(.036046,.00070),1:(.015950,.00031)}[p]
    extra = rate*(times-135)
    def costs(w,volume):
        return np.array([w@gap,2*initial*np.sqrt(w@gram@w),
                         w@(2*sigma*extra),w@(quadratic*(initial+extra)**2),
                         w@(2*length*volume)])
    return costs


def plan(times,volume):
    models = [state(p,np.array(times)) for p in (2,1)]
    n = len(times)
    def costs(w):
        return sum(m(w,volume) for m in models)
    for count in (3,4):
        result = minimize(lambda w:sum(costs(w)[:count])+costs(w)[4],np.ones(n)/n,
                          constraints={"type":"eq","fun":lambda w:sum(w)-1},
                          bounds=[(0,1)]*n,tol=1e-12)
        assert result.success
        print(times,"quadratic",count==4,"weights",result.x,"costs",costs(result.x),
              "estimated upper",result.fun)


if __name__=="__main__":
    plan([135,138.25,141.5],np.array([.00015,.00025,.002]))
    plan([135,138.25,141.5],np.zeros(3))
