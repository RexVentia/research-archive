from fractions import Fraction as F
from pathlib import Path
import csv
here=Path(__file__).resolve().parent
def records(path):
    with path.open() as f:return list(csv.DictReader(f))
def write():
    boxes={}
    for name in ('first_cells.csv','early_cells.csv','mid_cells.csv','outer_cells.csv','further_cells.csv'):
        for r in records(here/name):
            d,t,u=int(r['d']),F(r['from']),F(r['to'])
            l,h=F(r['G_lower']),F(r['G_upper']);assert u==t+F(1,16)
            q=boxes.get((d,t),(l,h)); l,h=max(l,q[0]),min(h,q[1]);assert l<=h
            boxes[d,t]=l,h
    for r in records(here.parent/'new-round/entropy/outer_positive.csv'):
        if not r["site"].isdigit():continue
        d=int(r['site']);l=F(r['G_lower_on_12_to_20'])
        for i in range(12*16,20*16):
            t=F(i,16)
            if (d,t) in boxes:
                a,b=boxes[d,t];assert max(a,l)<=b
                boxes[d,t]=max(a,l),b
    times={d:[] for d in range(15,25)}
    src=here.parent/'shortpaper-d15/combined_signs.csv'
    for r in records(src):
        if F(r['gap_upper'])<0 and int(r['d']) in times:times[int(r['d'])].append(F(r['time']))
    for src in (here/'older_nodes.csv',here/'fine_nodes.csv',here.parent/'next-distance/selected.csv'):
        for r in records(src):
            if F(r['G_upper'])<0 and int(r['d']) in times:times[int(r['d'])].append(F(r['theta']))
    summary=here.parent/'next-distance/front_summary.csv'
    for r in records(summary):
        d=int(r['d'])
        if d in times and r['first_certified_node']:times[d].append(F(r['first_certified_node']))
    with (here/'first_brackets.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','positive_through','negative_witness_at_or_before','G_lower_from_9_to_left'))
        for d in times:
            t=F(9);low=F(1)
            while (d,t) in boxes:
                l,h=boxes[d,t]
                if l<=0:break
                low=min(low,l);t+=F(1,16)
            times[d].extend(a for (j,a),(l,h) in boxes.items() if d==j and h<0)
            u=min(times[d],default=None);assert u is None or u>t
            w.writerow((d,str(t),str(u) if u is not None else '',f'{float(low):.7f}'))
if __name__=='__main__':write()
