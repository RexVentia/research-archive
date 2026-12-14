"""Pool independent A and B lower bounds and preserve separate error ledgers."""
from ledger import *
from integrate import read


def main():
    ends={p:F(sys.argv[p]) if len(sys.argv)>p else F(180) for p in (1,2)}
    stop=max(F(154),*ends.values())
    assert all(F(135)<=x<=196 and x*2==int(x*2) for x in ends.values())
    early=read(HERE/'archive.csv')
    streams={(n,p):table(n,p,F(154) if n==114 else ends[p])
             for n in (114,151) for p in (1,2)}
    with (HERE/'budgets.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('N pnum t startup_upper split_per_unit_upper projection_upper discard_upper total_upper'.split())
        for records in streams.values():
            for row,e,items in records.values():w.writerow(items)
    with (HERE/'nodes.csv').open('w',newline='') as f,(HERE/'late.csv').open('w',newline='') as g:
        w=csv.writer(f)
        w.writerow(['d','t','W_lower'])
        audit=csv.writer(g)
        audit.writerow('d t pnum N volume_upper component_lower'.split())
        for d in range(5,30):
            for i,val in enumerate(early[d]):
                w.writerow([d,F(i,2),decimal(val)])
            assert len(early[d])==271
            for i in range(271,int(2*stop)+1):
                t=F(i,2)
                total=F(-1)
                for p in (1,2):
                    best=F(0)
                    for n in (114,151):
                        if t not in streams[n,p]:continue
                        row,e,_=streams[n,p][t]
                        v=trace(n,p,d,t)
                        value=local(row,p,d,e,v)
                        audit.writerow([d,t,p,n,decimal(v,True),decimal(value)])
                        best=max(best,value)
                    total+=best
                w.writerow([d,t,decimal(total)])
            f.flush()
            print(d,flush=True)


if __name__=='__main__':main()
