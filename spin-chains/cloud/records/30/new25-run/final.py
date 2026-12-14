"""Replay three selected choices of time and method, reporting only certified negative windows."""
import csv,sys
from confirm import calculate,branch,F,folder,verified_start
data={}
def run():
    assert (folder.parent/'new-prefix'/'regenerate'/'bridge_2.csv').exists()
    tests=[
        ('100','100',F('116'),F(1,4096),1500),
        ('100','100',F('116.4'),F(1,1024),900),
        ('120','100',F('125.8'),F(1,1024),900)]
    labels=['theta','d','halfwidth','G_lo','G_hi','A_radius','B_radius','A_volume','B_volume','A_padding','B_padding','A_restart','B_restart','pieces']
    with (folder/'d25_witness.csv').open('w') as f:
        w=csv.writer(f);w.writerow(labels)
        for A,B,t,h,k in tests:
            a=branch(A,2);b=branch(B,1);assert t in a[0] and t in b[0]
            record=calculate(a,b,t,25,h,k);print(t,record[3],record[4],flush=True)
            if F(str(record[4]))<0:w.writerow([*record,A,B,k]);f.flush()
if __name__=='__main__':run()
