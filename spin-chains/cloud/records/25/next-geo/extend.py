from finer import *
known={}
for nm in ['first_cells.csv','early_cells.csv','mid_cells.csv','outer_cells.csv','further_cells.csv']:
 for row in csv.DictReader((here/'next-time'/nm).open()):
    d=int(row['d']);t=F(row['from']);known[d,t]=max(known.get((d,t),-2),F(row['G_lower']))
with (here/'extended_cells.csv').open('w') as fi:
 w=csv.writer(fi);w.writerow(['site','from','to','G_lower','method']);
 for d,start in [(23,F(507,16)),(24,F(585,16)),(22,F(533,8)),(21,F(987,16)),(20,F(457,8))]:
    t=start;vals=[]
    while t<F(171,2):
        old=known.get((d,t),F(-2));q=F(t*2).__floor__();j=(t-F(q,2))*16;assert j.denominator==1
        if old>0:b=old;flag='archived'
        else:b=check(d,F(q,2),int(j))[0];flag='through_order_10'
        if b<=0:break
        vals.append(b);w.writerow([d,t,t+F(1,16),c.outlo(b),flag]);t+=F(1,16)
    fi.flush();print(d,start,t,'intervals',len(vals),'min',c.outlo(min(vals)) if vals else None,'first undecided lower',c.outlo(b),flush=True)
