"""Collect one-sided component enclosures from the same archives as round three."""
import sys,csv
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'第三轮/严格比较'))
from archive import F,clip,old,record,forty,revised,trace_error,trace,table,decimal
def component(row,p,d,e,v):
    z=abs(1-2*F(row[f'y{d}']));u=2*F(row[f'u{d}'])
    eps=F('1e-5')
    assert e>=0 and v>=0
    if e>=F('.7'):return [F(0)]*3
    def arc(x):
        x=clip(x)
        return max(F(0),x*(1-2*e*e)-2*e*old.sqrtb(max(F(0),(1-e*e)*(1-x*x)))[1])
    x=old.sqrtb(max(F(0),1-clip(z+eps)**2-clip(u+eps)**2))[0]
    h=old.sqrtb(clip(z-eps)**2+clip(u-eps)**2)[0]
    return [max(F(0),arc(a)**2-4*v) for a in ((z-eps,x,0) if p==2 else (z-eps,u-eps,h))]
def get(p,t,d):
    if t<=135:
        if t<=40 or t>50 and d>=20:
            _,n,row,e=record(p,t,d<20)
        elif t<=50:
            if d<=22:n,row,e=forty(p,t)
            else:_,n,row,e=record(p,t,False)
        else:n,row,e=revised(p,t)
        if f'u{d}' in row:yield component(row,p,d,e,trace_error(n,d,p))
    else:
        for n in (114,151):
            rows=streams[n,p]
            if t in rows:
                row,e,_=rows[t]
                yield component(row,p,d,e,trace(n,p,d,t))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    streams={(n,p):table(n,p,F(154) if n==114 else F(196 if p==1 else 180))
             for n in (114,151) for p in (1,2)}
    with (Path(__file__).with_name('components.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow('d t AZ2 AM BZ2 BY BR2'.split())
        for i in range(393):
            t=F(i,2)
            for d in range(5,23):
                v={p:list(map(max,zip(*get(p,t,d),[F(0)]*3))) for p in (1,2)} if i else {2:[F(0),F(0)],1:[F(1,4),F(3,4),F(1)]}
                w.writerow([d,t,*map(decimal,v[2][:2]+v[1])])
            if not i%20:print(t,flush=True);f.flush()
