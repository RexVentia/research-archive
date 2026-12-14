"""Single-readout thresholds for unresolved d25, with the improved symmetric-product radius."""
from fractions import Fraction as F
from pathlib import Path
import csv,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'work24'))
import sharp_gap as sg
import latecheck as lc
from decide import phi,sqrtb,entropy,ceilD
from cap_witness import dec
def singlet_cap(row,e,cut,d):
    eps=F(2,10**6)
    a=abs(1-2*F(row[f'y{d}']));b=2*F(row[f'u{d}'])
    hi=sqrtb((a+eps)**2+(b+eps)**2)[1]
    lo=sqrtb(max(F(0),a-eps)**2+(b-eps)**2)[0]
    c_hi=sqrtb(1-lo*lo)[1]
    C=1-2*e*e;S=2*e*sqrtb(1-e*e)[1]
    assert 0<hi<C
    rho_upper=hi*C+c_hi*S
    # finite-to-semi-infinite: reduced single-site trace distance <=cut. det is 1-Lipschitz in trace distance.
    return (1-rho_upper**2)/4-cut
def main():
    sg.enable()
    A,B=lc.read(2),lc.read(1)
    with (here/'d25_singlet.csv').open('w') as ff:
        w=csv.writer(ff);w.writerow(('theta','detA_center','detA_uncond_lower','detA_sufficient','readout_shortfall','deltaB_uncond_lower','G25_uncond_lower','G25_uncond_upper','G25_conditional_upper'))
        for v,suff in [('116.5','.0381'),('119.5','.0376'),('120','.0375')]:
            t,star=F(v),F(suff);d=25;cut=lc.localcut(t,d);ee=2*entropy(ceilD(cut))[1]
            a,b=A[t],B[t]
            ea,eb=lc.radius(a,t,2),lc.radius(b,t,1)
            lc.fine.radius=lambda *args:ea
            al,ah=lc.fine.asym(a,114,50,d,pieces=600)
            lc.fine.radius=lambda *args:eb
            bl,bh=lc.fine.asym(b,114,50,d,pieces=600)
            lowerA=singlet_cap(a,ea,cut,d)
            y=F(a['y25']);u=F(a['u25']);cent=y*(1-y)-u*u
            cap=phi(F(0))[1]-phi(sqrtb(1-4*star)[1])[0]
            bl-=ee;bh+=ee;al-=ee;ah+=ee
            assert cap<bl and lowerA<star<cent and al<bh and ah>bl
            row=[str(t),dec(cent,False),dec(lowerA,False),suff,dec(star-lowerA,True),dec(bl,False),dec(al-bh,False),dec(ah-bl,True),dec(cap-bl,True)]
            w.writerow(row);print(*row)
if __name__=='__main__':main()
