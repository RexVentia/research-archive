"""Validate the Bessel-scale inversion, not a microscopic sign certificate."""
from pathlib import Path
import csv
import mpmath as mp
mp.mp.dps=50
base=Path(__file__).resolve().parent

def calc(d,e):
    return e*d/(d+1)*mp.besselj(d,e*d)

def main():
    with (base/'detuning-scale.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('epsilon','log_inverse_eta','largest_d_B_ge_eta','radius_two_term_expression','difference','difference_with_Debye_prefactor'))
        for e in map(mp.mpf,['0.05','0.1','0.2']):
            rate=mp.acosh(1/e)-mp.sqrt(1-e*e)
            pref=e/mp.sqrt(2*mp.pi)/(1-e*e)**mp.mpf('.25')
            for L in map(mp.mpf,['30','60','100','200','400','800']):
                guess=(L-mp.log(L)/2)/rate
                d=int(guess)+3
                while mp.log(calc(d,e))>=-L:d+=1
                while mp.log(calc(d,e))<-L:d-=1
                assert mp.log(calc(d,e))>=-L>mp.log(calc(d+1,e))
                shift=(mp.log(pref)+mp.log(rate)/2)/rate
                w.writerow((float(e),int(L),d,float(guess),float(d-guess),float(d-guess-shift)))
if __name__=='__main__':main()
