"""Check the negative sign with the archive's original one-site cap algorithm."""
import csv
import sys
from fractions import Fraction as F

from forward28 import HERE, WORK
from improve50 import getrow


def main():
    sys.path.insert(0,str(WORK/'continuation'))
    import prefix as old
    from retime import gain
    from edge_population import late_saving
    with (HERE/'independent133.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['t','G_upper','A_finite_upper','B_finite_lower','A_pad','B_pad','A_radius','B_radius'])
        for t in (F(133),F(267,2)):
            caps=[]
            for p in (2,1):
                with (HERE/f'transfer100_{p}.csv').open() as source:
                    budget=next(csv.DictReader(source))
                start=sum(F(budget[k]) for k in ('start_50_upper','split_upper','range_upper',
                                                  'discard_upper','segment_pad','distance_upper'))
                row=getrow(HERE/f'high28_{p}.csv',t)
                elapsed=t-100
                numerical=F(row['range_error'])+F(row['discard_error'])+F('2e-6')
                numerical-=elapsed*32*226*F('2.499e-9')
                splitting=old.cf.sharp(114,32,elapsed,F(p,4))-gain(p,32,F(100),t)-late_saving(p,32,F(100),t)
                assert numerical>0 and splitting>0
                radius=old.up(start+numerical+splitting)
                old.cf.core.fine.radius=lambda *_:radius
                lo,hi=old.cf.core.fine.asym(row,114,1,28,pieces=900)
                v=old.cf.volume(114,28,t,p,b=6)
                pad=old.up(old.cf.entropy_padding(row,p,28,radius,v))
                caps.append((old.up(hi) if p==2 else old.down(lo),pad,radius))
            (a,pa,ra),(b,pb,rb)=caps
            upper=a-b+pa+pb
            writer.writerow([t,*map(old.decimal,(upper,a,b,pa,pb,ra,rb))])
            f.flush()
            print(t,old.decimal(upper),flush=True)


if __name__=='__main__':
    main()
