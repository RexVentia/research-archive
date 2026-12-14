"""Envelope of two endpoint probability intervals on a closed time cell."""
from fractions import Fraction as F
from first_wait import dd,entropy,Fdet
def rect_delta(rect):
    (l,h),(u,v)=rect
    yl,yh=entropy(l),entropy(h)
    ceiling=entropy(F(1,2))[1] if l<=F(1,2)<=h else max(yl[1],yh[1])
    return min(yl[0],yh[0])-Fdet(v)[1],ceiling-Fdet(u)[0]
def cell_rect(p,a,b,h):
    result=[]
    for i,(kind,top) in enumerate([('y',F(1)),('D',F(1,4))]):
        pad=dd(2,F(p,4),kind)*h*h/8
        result.append((max(F(0),min(a[i][0],b[i][0])-pad),min(top,max(a[i][1],b[i][1])+pad)))
    return result
