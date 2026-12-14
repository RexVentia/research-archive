"""Compute two-sided half-line bounds at saved high-rank nodes near theta=133.5."""
import csv
import sys
from fractions import Fraction as F
from forward28 import HERE, WORK
from high28 import STEPS
from spherical28 import cap


def advance_radius(old, p, inherited, row, start, t, steps, improved=False):
    from retime import gain
    # Extend the 3e-9 local residual allowance to 4e-9 at rank 150.
    extra = (t-start)*steps*2*(113+11)*F(1,10**9)
    if improved:
        from rounding28 import post_saving
        from edge_population import late_saving
        extra -= post_saving((t-start)*steps) + late_saving(p,steps,start,t)
    return (inherited+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)
            +old.cf.sharp(114,steps,t-start,F(p,4))-gain(p,steps,F(start),t)+extra)


def main(incremental=False,tight=False,bridge=False):
    tight = tight or bridge
    sys.path.insert(0,str(WORK/"continuation"))
    import prefix as old
    radii={}
    data={}
    for p in (2,1):
        e,kind,_,_=old.choose(p,F(100),28)
        assert kind=="mid"
        radii[p]=e
        if bridge:
            from transfer100 import transferred_radius
            radii[p]=transferred_radius(p)
        with (HERE/f"high28_{p}.csv").open() as f:
            data[p]={F(row["t"]):row for row in csv.DictReader(f)}
    times=sorted(x for x in data[1].keys()&data[2].keys() if x>=130)
    if not times:
        raise SystemExit("Neither pair of trajectories has reached theta=130.")
    output=HERE/("highrank_bridge.csv" if bridge else "highrank_tight.csv" if tight else "highrank_certificate.csv")
    append=incremental and output.exists()
    if append:
        with output.open() as f:
            done={F(row['t']) for row in csv.DictReader(f) if row.get('B_center_b')}
        times=[t for t in times if t not in done]
    with output.open("a" if append else "w",newline="") as f:
        writer=csv.writer(f)
        if not append:
            writer.writerow(["t","G_lower","G_upper","A_high_radius","B_high_radius",
                             "A_center_z","A_center_b","B_center_z","B_center_b",
                             "A_volume","A_high_pad","B_volume","B_high_pad",
                             "A_lower","A_upper","B_lower","B_upper"])
        for t in times:
            intervals=[]
            radius=[]
            centers=[]
            padding=[]
            for p in (2,1):
                row=data[p][t]
                er=advance_radius(old,p,radii[p],row,100,t,STEPS,bridge)
                if tight and not bridge:
                    from rounding28 import recovered_radius
                    er-=recovered_radius(t)
                assert 0<er<F(1,10)
                radius.append(old.decimal(old.up(er)))
                centers.extend([str(1-2*F(row["y28"])),str(2*F(row["u28"]))])
                v=old.cf.volume(114,28,t,p)
                if tight:
                    v=min(v,*(old.cf.volume(114,28,t,p,b=b) for b in (7,8)))
                elif t>=134:
                    v=min(v,old.cf.volume(114,28,t,p,b=8))
                prior_e,_,prior_row,_=old.choose(p,t,28)
                caps=[]
                for r,rad in ((row,er),(prior_row,prior_e)):
                    if bridge:
                        lo,hi=cap(r,rad)
                    else:
                        old.cf.core.fine.radius=lambda *_:rad
                        lo,hi=old.cf.core.fine.asym(r,114,1,28,pieces=2400 if tight else 800)
                    pad=old.cf.entropy_padding(r,p,28,rad,v)
                    if not caps:
                        padding.extend([old.decimal(old.up(v)),old.decimal(old.up(pad))])
                    caps.append((lo-pad,hi+pad))
                intervals.append((max(x[0] for x in caps),min(x[1] for x in caps)))
            (al,ah),(bl,bh)=intervals
            assert al<=ah and bl<=bh
            writer.writerow([str(t),old.decimal(old.down(al-bh)),old.decimal(old.up(ah-bl)),
                             *radius,*centers,*padding,old.decimal(old.down(al)),old.decimal(old.up(ah)),
                             old.decimal(old.down(bl)),old.decimal(old.up(bh))]);f.flush()


if __name__=="__main__":
    main("--incremental" in sys.argv,"--tight" in sys.argv,"--bridge" in sys.argv)

