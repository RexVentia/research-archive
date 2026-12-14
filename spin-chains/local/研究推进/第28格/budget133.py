"""Separate inherited error and post-100 error at the negative central estimate."""
import csv
import sys
from fractions import Fraction as F
from functools import cache
from forward28 import HERE, WORK


def main():
    sys.path.insert(0,str(WORK/"continuation"))
    import prefix as old
    t=F(267,2)
    segments={2:[("new",110),("fast110",130),("ext130",t)],1:[("new",t)]}
    data={}
    with (HERE/"budget133.csv").open("w",newline="") as f:
        out=csv.writer(f)
        out.writerow(["pnum","radius","inherited_at_100","range_since_100",
                      "discard_since_100","rounding_per_segment_sum","split_since_100"])
        for p in (2,1):
            radius,branch,row,_=old.choose(p,t,28)
            assert branch==segments[p][-1][0]
            start,kind,_,_=old.choose(p,F(100),28)
            assert kind=="mid"
            sources={n:r for n,_,r,_ in old.sources(p,True)}
            amounts=[sum(F(sources[name][F(end)][key]) for name,end in segments[p])
                     for key in ("range_error","discard_error")]
            pad=F(2,10**6)*len(segments[p])
            split=radius-start-sum(amounts)-pad
            assert split>=0
            data[p]=(radius,row,start,*amounts,pad,split)
            out.writerow([p,*[float(x) for x in (radius,start,*amounts,pad,split)]])

    @cache
    def cap(p,e):
        row=data[p][1]
        old.cf.core.fine.radius=lambda *_:e
        lo,hi=old.cf.core.fine.asym(row,114,1,28,pieces=600)
        pad=old.cf.entropy_padding(row,p,28,e,old.cf.volume(114,28,t,p))
        return lo-pad,hi+pad

    rA,rB=data[2][0],data[1][0]
    cases={f"A_{s}_B_1":(F(s)*rA,rB) for s in ("0.5","0.6","0.65","0.7")}
    cases.update({f"A_1_B_{s}":(rA,F(s)*rB) for s in ("0","0.2","0.3","0.4","0.5")})
    cases.update({name:tuple(data[p][0]-data[p][idx] for p in (2,1))
                  for name,idx in (("remove_post100_discard",4),("remove_post100_split",6))})
    for retained in (F(1,4), F(1,3), F(1,2)):
        cases[f"retain_post100_discard_{retained}"]=tuple(
            data[p][0]-(1-retained)*data[p][4] for p in (2,1))
    cases["retain_inherited_only"]=(data[2][2],data[1][2])
    sys.path.insert(0,str(WORK/"new"))
    import cert28 as geometry
    with (HERE/"sensitivity133.csv").open("w",newline="") as f:
        out=csv.writer(f);out.writerow(["conditional_scenario","radius_A","radius_B","G_upper","compatible_G_lower","A_z","A_b","B_z","B_b"])
        for name,(a,b) in cases.items():
            upper=cap(2,a)[1]-cap(1,b)[0]
            witness=[]
            if upper > 0 and a and b:
                for p,e,sign in ((2,a,1),(1,b,-1)):
                    z,x=geometry.center(data[p][1])
                    u,v=geometry.candidate(z,x,e,sign,F(999,1000))
                    assert geometry.fidelity_lower(z,x,u,v) >= 1-e*e
                    witness.append((u,v,*geometry.de(u,v)))
            extra = ([old.decimal(old.down(witness[0][2]-witness[1][3])),
                      *witness[0][:2],*witness[1][:2]] if witness else [""]*5)
            out.writerow([name,float(a),float(b),old.decimal(old.up(upper)),*extra]);f.flush()


if __name__=="__main__":
    main()

