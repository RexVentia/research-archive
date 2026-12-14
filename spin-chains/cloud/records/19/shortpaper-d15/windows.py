"""A rigorous two-sided interval around the specified negative sample."""
from fractions import Fraction as F
from decide import rows,asym,sqrtb
from summarize import outward
import sys
def get(n,s,R,d,t,half_width):
    a=rows(2,n,s,R)[t]; b=rows(1,n,s,R)[t]
    al,ah=asym(a,n,s,d,extra=half_width/2)
    bl,bh=asym(b,n,s,d,extra=half_width*sqrtb(F(3,16))[1])
    return al-bh,ah-bl
if __name__=='__main__':
    n,s,r,d=map(int,sys.argv[1:5]);t,w=map(F,sys.argv[5:7])
    l,h=get(n,s,r,d,t,w)
    print(d,t-w,t+w,outward(l,False),outward(h,True))
