"""Apply a proved change of center only along the matching archive ancestry."""
import csv
import sys
from fractions import Fraction as F

from forward28 import HERE, WORK
from transfer100 import transferred_radius
from rounding28 import check_gate
from spherical28 import cap


def main():
    sys.path.insert(0,str(WORK/'continuation'))
    import prefix as old
    from retime import gain
    from edge_population import late_saving
    t=F(267,2)
    paths={2:[('new',100,110,24),('fast110',110,130,20),('ext130',130,t,24)],
           1:[('new',100,t,24)]}
    check_gate(150,13,F('8.3e-11'),F('5e-10'))
    results=[]
    for p in (2,1):
        data={name:r for name,n,r,_ in old.sources(p,True) if n==114}
        old_start,kind,_,_=old.choose(p,F(100),28)
        assert kind=='mid'
        spent=F(0)
        refund=F(0)
        for name,a,b,s in paths[p]:
            row=data[name][b]
            count=2*113*s*(b-a)
            assert F(row['range_error'])>count*F('2.499e-9')
            spent+=F(row['range_error'])+F(row['discard_error'])+F('2e-6')
            spent+=old.cf.sharp(114,s,F(b-a),F(p,4))-gain(p,s,F(a),F(b))
            refund+=count*F('2.499e-9')+late_saving(p,s,a,b)
        previous,branch,ref,_=old.choose(p,t,28)
        assert branch==name and ref==row and abs(old_start+spent-previous)<F('1e-12')
        er=transferred_radius(p)+spent-refund
        assert 0<er<previous
        low,high=cap(row,er)
        v=min(old.cf.volume(114,28,t,p,b=b) for b in (6,7,8))
        pad=old.cf.entropy_padding(row,p,28,er,v)
        results.append((low-pad,high+pad,er,v,pad))
    (al,ah,ae,av,ap),(bl,bh,be,bv,bp)=results
    fields=['t','G_lower','G_upper','A_radius','B_radius','A_volume','B_volume','A_entropy_pad','B_entropy_pad']
    record=[str(t),old.decimal(old.down(al-bh)),*[old.decimal(old.up(x)) for x in (ah-bl,ae,be,av,bv,ap,bp)]]
    with (HERE/'archive133_bridge.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(fields)
        writer.writerow(record)
    print(dict(zip(fields,record)))


if __name__=='__main__':
    main()
