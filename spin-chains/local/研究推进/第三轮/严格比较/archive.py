"""Use second-round bounds, then replace by better matched histories where available."""
from ledger import *
from integrate import read
from retime import gain
from edge_population import late_saving
from continue_witness import errors


@cache
def forty(p,t):
    folder=old.PRIOR/'next-certs/next-shell'
    e=F('4e-6')
    for steps,rank,end,duration in [(144,36,40,40),(192,48,t,t-40)]:
        with (folder/f'run_{p}_72_{steps}_{rank}.csv').open() as f:
            row=next(r for r in csv.DictReader(f) if F(r['t'])==end)
        e+=F(row['range_error'])+F(row['discard_error'])+old.cf.sharp(72,steps,F(duration),F(p,4))
    return 72,row,e


@cache
def revised(p,t):
    if t<=100:
        key,n,row,e=record(p,t,True)
        if t>80:
            key,n,rows,radius=next(item for item in old.sources(p,True) if item[0]=='tube80')
            row=rows[t]
            e=radius(row,t)
        start=int(key[4:])
        s=32 if start==50 else 36
        e-=max(F(0),old.cf.sharp(n,s,t-start,F(p,4))-split(n,p,s)*(t-start))
        if start>50:
            # The tube inherits the exact 114-site 50-to-start path in continue_witness.
            inherited=errors(p,F(start),local=True)[1][2]
            e-=max(F(0),inherited-split(114,p,60)*(start-50))
        return n,row,e
    segments=[('new',100,t,24)] if p==1 or t<=110 else [
        ('new',100,110,24),('fast110',110,min(t,F(130)),20)]
    if t>130 and p==2:segments.append(('ext130',130,t,24))
    e=transferred_radius(p)
    data={key:rows for key,n,rows,_ in old.sources(p,True) if n==114}
    for key,a,b,s in segments:
        row=data[key][b]
        projected=F(row['range_error'])-2*113*s*(b-a)*F('2.499e-9')
        assert projected>=0
        e+=projected+F(row['discard_error'])+F('2e-6')
        e+=old.cf.sharp(114,s,b-a,F(p,4))-gain(p,s,F(a),F(b))-late_saving(p,s,a,b)
    return 114,row,e


@cache
def outer(p,t):
    if t<=50:return record(p,t,False)[1:]
    e,key,row,_=old.choose(p,t,27)
    return 114,row,e


def one(p,t,d):
    if t<=50:
        if d==27:n,row,e=outer(p,t)
        elif t>40 and d<=22:n,row,e=forty(p,t)
        else:return F(0)
    elif t<=100:
        n,row,e=revised(p,t) if d<20 else outer(p,t)
    else:
        n,row,e=revised(p,t)
    if f'u{d}' not in row:return F(0)
    return local(row,p,d,e,trace_error(n,d,p))


def main():
    check_gate(150,13,F('8.3e-11'),F('5e-10'))
    old_data=read(PREV/'频率/严格核验/nodes.csv')
    with (HERE/'archive.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['d','t','W_lower'])
        for d in range(5,30):
            w.writerow([d,0,'-0.25'])
            gain_sum=0
            for j in range(1,271):
                t=F(j,2)
                baseline=old_data[d][j] if d<=26 else F(-1)
                proposed=one(1,t,d)+one(2,t,d)-1
                result=max(baseline,proposed)
                gain_sum+=result-baseline
                w.writerow([d,t,decimal(result)])
            f.flush()
            print(d,float(gain_sum/270),flush=True)

if __name__=='__main__':main()
