"""Reproduce emphasized negative witnesses and the node where the witness m fails."""
import csv
from fractions import Fraction as F
from pathlib import Path
from echo_witness import evalnode
from witness_gap import dbA,dbB,bell,radius
from check import outlo,outhi
from continue_witness import check_one
rdir=Path(__file__).resolve().parent
with (rdir/'key_checks.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(('d','theta','type','G_lower','G_upper','EA_upper','EB_upper'))
    for t,n in [(F(189,2),1400),(F(97),216),(F(195,2),216),(F(201,2),216),(F(101),216)]:
        for d,t_,l,h,ea,eb in evalnode(t,[23],n):
            w.writerow((d,t_,'echo',l,h,ea,eb))
        for d,t_,l,h,ea,eb in check_one(t,[23],n):
            w.writerow((d,t_,'global_tail',l,h,ea,eb))
with (rdir/'witness_separation.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(('d','theta','m_lower','m_upper'))
    for d,t in [(20,F(67)),(20,F(80)),(21,F(77))]:
        n,s,aa=dbA;b=dbB[-1][t];a=aa[t];bell.c.radius=lambda z,n,s:radius(z,n,s)
        l,h=bell.bounds(a,b,d,n,s,F(0));w.writerow((d,t,outlo(l),outhi(h)))
