"""Uniform sampling theorem constants and numerical single-gap estimates.
The trajectory values are exploratory. Exact integer moments and alias/tail
bounds apply to exact half-line samples of the same observable.
"""
import csv,json,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np

HERE=Path(__file__).resolve().parent
M=14
def moments(pnum,m=M):
    # Integer amplitudes of (2K)^m Omega divided by product amplitudes.
    # Bit zero is the field site. Each application adds at most one site.
    prev=[1]
    vals=[F(1)]
    for n in range(1,m+1):
        prev=prev*2
        ans=[]
        for k,x in enumerate(prev):
            y=2*(k&1)*x
            for j in range(n-1):
                if ((k>>j)^(k>>(j+1)))&1:y+=x-prev[k^(3<<j)]
            ans.append(y)
        weights=[pnum**k.bit_count()*(4-pnum)**(n-k.bit_count()) for k in range(2**n)]
        vals.append(F(2*sum(w*x*y for w,x,y in zip(weights,prev,ans)),16**n))
        vals.append(F(sum(w*x*x for w,x in zip(weights,ans)),16**n))
        prev=ans
    return vals

def moment(pnum,m=M):
    return moments(pnum,m)[-1]

def eps(x):
    return F(math.isqrt(int(x*10**48))+1,10**24)
def record():
    a,b=moment(2),moment(1)
    assert moment(1,1)==F(1,4) and moment(2,1)==F(1,2)
    alias=4*(F(9,10)*eps(a)+F(9,5)*eps(b))/23**M
    assert alias<F(1,10**7)
    pair=[]
    for p in (2,1):
        mu=moments(p)
        pair.append(sum(math.comb(2*M,k)*mu[k]*mu[2*M-k] for k in range(2*M+1)))
    alias_W=8*sum(map(eps,pair))/23**M
    out=dict(m=M,norm_sq_A=str(a),norm_sq_B=str(b),alias_upper=str(alias),alias_decimal=float(alias),
             pair_norm_sq_AB=list(map(str,pair)),W_alias_upper=str(alias_W),W_alias_decimal=float(alias_W))
    print(out)
    return out

def previous(alias):
    """Reuse the archived certified lower bounds for the full discrete sum."""
    src=HERE.parents[1]/'第三轮'/'窄窗'/'band.csv'
    with src.open() as f, (HERE/'previous.csv').open('w',newline='') as dst:
        w=csv.writer(dst)
        w.writerow('R b cutoff old_error sampling_error_upper old_lower new_lower'.split())
        for row in csv.DictReader(f):
            r,b=int(row['R']),int(row['b'])
            cutoff=F('12.56636')-F(4*b,r*r)
            assert cutoff>0
            err=alias*(23/cutoff)**M
            new=max(F(row['lower']),F(row['trap_plus_one_lower'])-1-err)
            w.writerow([r,b,str(cutoff),row['remainder_upper'],
                        f'{math.ceil(err*10**12)/10**12:.12f}',row['lower'],
                        f'{math.floor(new*10**12)/10**12:.12f}'])
def rows(rank):
    data=np.genfromtxt(HERE/f'window_{rank}.csv',delimiter=',',names=True)
    t=data['t']
    assert np.array_equal(t,np.arange(180,212.25,.25))
    for num in [15,18,20]:
        h=F(num,100)
        # sinc(x) = sin(x)/x. Fourier support is [-8h,8h].
        k=float(h)*np.sinc(float(h)*(t-196)/np.pi)**8/(151*np.pi/315)/4
        # On exact nodes the omitted total mass <= tail, using pi>3.14159.
        tail=2/(7*(151*F(314159,100000)/315)*(16*h)**7)
        total=k@data['score']
        c=k@data['c']
        b=k@data['b']
        # Same beta, using only one bit with coefficient .55.
        bit=.55*c+1.8*b-k.sum()*(np.log(2*np.cosh(.55))+np.log(np.cosh(1.8)))
        yield [rank,float(h),float(8*h*24**2),k.sum(),float(tail),c,b,bit,total,
               total-4.6*float(tail)-1e-7]
if __name__=='__main__':
    rec=record()
    (HERE/'sampling.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='utf8')
    previous(F(rec['W_alias_upper']))
    with (HERE/'window_summary.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('rank h kappa sampled_mass missing_mass_cap c b bit_sum score_sum score_after_sampling_allowance'.split())
        for rank in [32,48]:
            for row in rows(rank):
                print(row)
                w.writerow(row)
