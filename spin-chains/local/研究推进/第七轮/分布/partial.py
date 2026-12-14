"""Keep individual observations even when a full shell was not stored."""
from laplace import *
rows=[]
for rank in tags:
    a,b=raw(rank,2),raw(rank,1)
    end={16:750,24:400}[rank]
    for stride in (5,10):
        ts=np.arange(stride,end+1,stride)
        for R in range(6,33):
            w=weightsR(ts,R,stride);tail=survival((end+stride/2)/R**2)
            values=np.array([[field(a[t,j][:3],b[t,j][:3]) if (t,j) in a and (t,j) in b else np.nan for j in range(R,2*R)] for t in ts])
            missing=1-w@np.isfinite(values).mean(1)
            v=w@np.nan_to_num(values).mean(1)
            rows.append([rank,stride,R,missing-tail,tail,v,v-missing,v+missing])
        print(rank,stride,runs(r[2] for r in rows if r[:2]==[rank,stride] and r[-2]>0))
save(D/'partial.csv','rank step R early_missing tail measured lower upper',rows)
