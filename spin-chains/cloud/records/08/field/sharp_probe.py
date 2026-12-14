"""Extend the half-line infinite-volume residual certificate with the original integer kernel."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path
import sharp_kernel as c

def run(cutoff,case_pairs,name):
    cases={}
    for d,t in case_pairs:
        cases.setdefault(t,[]).append(d)
    items=c.configurations(cutoff+1,True)
    print(f'cutoff {cutoff}, number of states {sum(level<=cutoff for _,level in items)}',flush=True)
    runs=[c.certify(p,items,cutoff,cases,True) for p in (F(1,2),F(1,4))]
    rows=[]
    for t,ds in sorted(cases.items()):
        (a,ea,sa),(b,eb,sb)=[run[t] for run in runs]
        for d in ds:
            lo=a[d][0]-b[d][1]-sa-sb
            hi=a[d][1]-b[d][0]+sa+sb
            row=(cutoff,d,t,c.decimal_outward(ea,True,12),c.decimal_outward(eb,True,12),
                 c.decimal_outward(sa+sb,True,10),c.decimal_outward(lo),c.decimal_outward(hi,True))
            rows.append(row)
            print(row,flush=True)
    path=Path(__file__).resolve().parent/name
    with path.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('cutoff','distance','theta','state_error_A','state_error_B','extra_error_after_spectral_enclosure','gap_lo','gap_hi'));w.writerows(rows)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('cutoff',type=int)
    parser.add_argument('output')
    parser.add_argument('cases',nargs='+',help='distance@time, e.g. 9@65/4')
    args=parser.parse_args()
    run(args.cutoff,[(int(v.split('@')[0]),F(v.split('@')[1])) for v in args.cases],args.output)
