"""Original qubit fidelity-cap enclosure with configurable rational subdivisions."""
from check import radius
from decide import F,sqrtb,face

def asym(row,n,s,d,extra=F(0),pieces=216):
    E=radius(row,n,s)+extra;assert E<F(1,4)
    y=F(row[f'y{d}']);u=F(row[f'u{d}']); a=abs(1-2*y);b=2*u
    eps=F(2,10**6)
    al,ah=max(F(0),a-eps),min(F(1),a+eps)
    bl,bh=max(F(0),b-eps),min(F(1),b+eps)
    cl=sqrtb(max(F(0),1-ah**2-bh**2))[0]
    ch=min(F(1),sqrtb(max(F(0),1-al**2-bl**2))[1])
    width=2*E
    a0=max(F(0),al-width);a1=min(F(1),ah+width)
    results=[]
    r0lo=sqrtb(1-ah**2)[0];r0hi=sqrtb(1-al**2)[1]
    for j in range(pieces):
        l=a0+(a1-a0)*j/pieces;r=a0+(a1-a0)*(j+1)/pieces
        da=max(F(0),l-ah,al-r)
        rad=sqrtb(max(F(0),width*width-da*da))[1]
        low=max(F(0),cl-rad)
        high=min(F(1),ch+rad)
        bho=min(F(1),bh+rad);blo=max(F(0),bl-rad)
        low=max(low,sqrtb(max(F(0),1-r*r-bho*bho))[0])
        high=min(high,sqrtb(max(F(0),1-l*l-blo*blo))[1])
        rlo=sqrtb(1-r*r)[0];rhi=sqrtb(1-l*l)[1]
        if r0lo*rlo>0:
            dr=max(F(0),rlo-r0hi,r0lo-rhi)
            budget=width**2-da**2-dr**2
            if budget<0:continue
            cos0=max(F(-1),1-budget/(2*r0lo*rlo))
            if cos0>=0:
                sine=min(F(1),sqrtb(1-cos0**2)[1])
                low=max(low,rlo*(cl*cos0/r0hi-bh*sine/r0lo))
                high=min(high,rhi*(ch/r0lo+bh*sine/r0lo))
        if high<low:continue
        results.append((face(r,high)[0],face(l,low)[1]))
    assert results
    return min(x for x,_ in results),max(y for _,y in results)
