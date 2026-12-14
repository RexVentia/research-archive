"""Certify the two separate entropy contributions along t=d^2/4."""
from fractions import Fraction as F
from pathlib import Path
import csv
import split_kernel as c
def diff(A,B):return (A[0]-B[1],A[1]-B[0])
def main():
    cut=60
    ds=(4,5,6,7,8,9)
    cases={F(d*d,4):[d] for d in ds}
    items=c.configurations(cut+1,True)
    runs=[c.certify(p,items,cut,cases,True) for p in (F(1,2),F(1,4))]
    rows=[]
    for d in ds:
        t=F(d*d,4)
        A,B=[r[t][0][d] for r in runs]
        J,M=diff(A[0],B[0]),diff(A[1],B[1]); G=diff(J,M)
        r=[d,str(t)]
        for E in (J,M,G,A[2],B[2],diff(A[3],B[3])):
            r.extend((c.decimal_outward(E[0]),c.decimal_outward(E[1],True)))
        rows.append(r);print(*r[:8],flush=True)
    with Path(__file__).with_name('certified_split.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('d t diag_low diag_high mix_low mix_high gap_low gap_high lam_A_low lam_A_high lam_B_low lam_B_high angle_low angle_high'.split());w.writerows(rows)
if __name__=='__main__':main()
