"""Collect z, transverse length, global and volume radii without discarding their dependence."""
from pathlib import Path
import csv,sys
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'第三轮/严格比较'))
from archive import *
from gamma_bound import decimal
def choices(p,t,d):
    if t<=40:
        _,n,row,e=record(p,t,True)
        yield 'early',row,e,trace_error(n,d,p)
        if d>=19:
            _,n,rows,r=next(x for x in old.sources(p,True) if x[0]=='init')
            yield 'init',rows[t],r(rows[t],t),trace_error(n,d,p)
    elif t<=50:
        n,row,e=forty(p,t)
        yield '40',row,e,trace_error(n,d,p)
    elif t<=135:
        n,row,e=revised(p,t)
        yield 'rev',row,e,trace_error(n,d,p)
        if d>=19 and t<=100:
            for k,n,rows,r in old.sources(p,True):
                if (k=='mid' or k=='init' and t<=80) and t in rows and f'u{d}' in rows[t]:
                    assert (k,n) in [('mid',114),('init',102)]
                    v=old.vol(102,d,80,p) if k=='init' else trace_error(n,d,p)
                    yield k,rows[t],r(rows[t],t),v
    else:
        for n in (114,151):
            if t in streams[n,p]:
                row,e,_=streams[n,p][t]
                yield str(n),row,e,trace(n,p,d,t)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    streams={(n,p):table(n,p,F(154) if n==114 else F(196 if p==1 else 180))
             for n in (114,151) for p in (1,2)}
    with (Path(__file__).resolve().parent/'centers.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('i d side history z u e v'.split())
        for i in range(1,393):
            t=F(i,2)
            for d in range(11,22):
                for p,side in [(1,'B'),(2,'A')]:
                    for key,row,e,v in choices(p,t,d):
                        if f'u{d}' not in row:continue
                        z=abs(1-2*F(row[f'y{d}']));u=2*F(row[f'u{d}'])
                        assert min(e,v,u,z)>=0
                        w.writerow([i,d,side,key,z,u,decimal(e,True),decimal(v,True)])
            if i%40==0:print(i,flush=True);f.flush()

