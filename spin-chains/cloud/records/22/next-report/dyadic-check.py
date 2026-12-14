"""Diagnostic on archived MPS. This output alone is not a certified infinite-chain bound."""
import csv
import gzip
from math import sqrt,ceil,floor
from pathlib import Path
here=Path(__file__).resolve().parent
def read(path):
    with gzip.open(path,"rt") as f:
        return {(float(r["theta"]),int(r["d"])):tuple(float(r[k]) for k in ("occupation","small_eigenvalue"))
                for r in csv.DictReader(f) if float(r["theta"]) in (50,200,800)}
def shell(t):
    return list(range(ceil(sqrt(t)-.5),floor(2*sqrt(t)-.5)+1))
def m(a,b):
    return a[1]*(1-a[1])+b[0]*(1-b[0])-b[1]*(1-b[1])-.25
with (here/"dyadic-check.csv").open("w") as out:
    wr=csv.writer(out);wr.writerow(("run","theta","next_theta","d_parent","d_child","m_parent","m_child","difference"))
    for path in sorted((here.parent/"horizon-front").glob("*_p50.csv.gz")):
        a,b=read(path),read(path.with_name(path.name.replace("p50","p25")))
        for t in (50,200):
            old=shell(t)
            for d in shell(4*t):
                j=max(old[0],min(old[-1],d//2))
                p=m(a[t,j],b[t,j]);c=m(a[4*t,d],b[4*t,d])
                wr.writerow((path.name.split("_p50")[0],t,4*t,j,d,p,c,c-p))
if __name__=="__main__":
    data=list(csv.DictReader((here/"dyadic-check.csv").open()))
    for t in ("50","200"):
        r=[x for x in data if x['theta']==t]
        print(t,len(r),min((float(x['difference']),x['run'],int(x['d_parent']),int(x['d_child'])) for x in r),max(float(x['difference']) for x in r),sum(1 for x in r if float(x['difference'])<0))
