"""Replay the fresh 80-site trajectories into a continuous half-line positive-sign prefix."""
from cert28 import F,cf,out,down,up,decimal
from windows import initial,sqrtb
from decide import floorD,ceilD
import sys
from order_cert import BASE
sys.path.insert(0,str(BASE/'input/prior/next-certs/next-time'))
from first_wait import node,entropy,Fdet
from cell_envelope28 import rect_delta,cell_rect
from functools import cache
from math import factorial
import csv
@cache
def et(p,t):
    return up(initial.tail(80,F(t),F(p,4)))
def main():
    # At every time <=9, the implicit rightmost defect tail is <=((t/2)^28/28!)^2.
    assert entropy(F(1,2))[0]-entropy(F(1,4))[1]>F(1,8)
    assert F(44,7)*F(9,2)**28/factorial(28)<F(1,100000)
    nodes={}
    for p,rk in [(2,44),(1,40)]:
        ns={}
        with (out/f'run_{p}_80_32_{rk}.csv').open() as f:
            for row in csv.DictReader(f):
                t=F(row['t'])
                if t<9:continue
                e=F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+cf.sharp(80,32,t,F(p,4))+et(p,t.__ceil__())
                ns[t]=node(row,28,e)
        nodes[p]=ns
    ts=sorted(nodes[1].keys() & nodes[2].keys());assert ts[0]==9 and ts[-1]==52
    L=F(186603,100000);t=ts[0];least=F(1)
    def at(p,t,u):return rect_delta(cell_rect(p,nodes[p][t],nodes[p][u],u-t))
    with (out/'early28.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['left','right','G_lower']);w.writerow(['0','9','0.12499'])
        for u in ts[1:]:
            assert u-t==F(1,16)
            v=down(at(2,t,u)[0]-at(1,t,u)[1])
            assert v>0,(t,u,float(v))
            w.writerow([str(t),str(u),decimal(v)]);t=u;least=min(v,least)
    print('complete through',t,'minimum',decimal(least))
if __name__=='__main__':main()
