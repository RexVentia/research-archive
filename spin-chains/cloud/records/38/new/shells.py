"""Test unweighted whole spatial shells, including every outer site, on the half-line."""
from cert28 import F,out,down,up,decimal
from retime import proof
from fractions import Fraction
import csv
def main():
    t=F(135);g={}
    with (out/'shell_sites.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['site','G_lower','G_upper'])
        for d in range(12,38):
            row=proof(t,d,F(0),180);g[d]=(F(row[3]),F(row[4]));w.writerow([d,row[3],row[4]]);f.flush()
    with (out/'shells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['R','theta','mean_lower','mean_upper','sites_at_most_minus_0.01'])
        for R in range(12,20):
            x=[g[d] for d in range(R,2*R)];v=[sum(a[k] for a in x)/R for k in (0,1)]
            row=[R,str(t),decimal(down(v[0])),decimal(up(v[1])),sum(a[1]<=-F(1,100) for a in x)]
            w.writerow(row);print(row,flush=True)
if __name__=='__main__':main()
