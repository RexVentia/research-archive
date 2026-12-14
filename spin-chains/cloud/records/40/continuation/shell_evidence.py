"""Certify a shell from disjoint contiguous blocks, with explicit reference states."""
import csv
import os
import sys
from functools import cache
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
from block_tensor import nn, entropy, chain, local_vectors, approx_tensor, Q

here = Path(__file__).resolve().parent
root = here.parent
sys.path.insert(0, str(root/'new'))
from cert28 import cf, up, decimal
from retime import choose, gain, proof, BASE
from decide import ceilD, entropy as binary_entropy
time = F(267,2)

def bounded(center, radius):
    return nn(center) + iv.mpf([-1,1])*nn(radius)

def atanh(r):
    return iv.log((1+r)/(1-r))/2

def vertex(v):
    x,y,z=v
    r=iv.sqrt(x*x+y*y+z*z)
    assert r>0 and r<1
    k=atanh(r)/r
    h=atanh(z)
    g=(k*x,k*y,k*z-h)
    norm=iv.sqrt(sum(s*s for s in g))
    mu=sum(a*b for a,b in zip(g,v))
    c=norm*iv.sqrt(1-r*r)
    d=(x*x+y*y)*h*h
    return entropy(z)-entropy(r), k, g, norm, mu, c, d, (1-r)/2

def root_bound(c, d):
    return (c+iv.sqrt(c*c+4*d))/2

def upper_text(value):
    # Outward conversion: exact binary64 endpoint and a directed rational grid.
    return decimal(up(F.from_float(float(value.b))+F(1,10**12)))

@cache
def short_radius(p):
    src=BASE/'input/prior/new25-precision'/f'run_132_{p}_114_22_{100 if p==2 else 84}.csv'
    with src.open() as f: row=next(r for r in csv.DictReader(f) if F(r['t'])==time)
    with (BASE/'results'/f'bridge_120_{p}.csv').open() as f: bridge=F(next(csv.DictReader(f))['transferred_radius'])
    assert bridge<cf.center_start(120,p)
    r=cf.center_start(132,p)+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+cf.sharp(114,22,time-132,F(p,4))
    r+=bridge-cf.center_start(120,p)-gain(p,32,F(50),F(100))-gain(p,24,F(100),F(120))-gain(p,30,F(120),F(132))
    return up(r)

@cache
def exact_block(p,left,right):
    """Variance uses all mixed terms from one actual reference global state."""
    count=right-left+1
    path=here/'inputs'/f'prefix_{p}_267.npz'
    if not path.exists(): path=root/'old/new25-precision'/f'prefix_{p}_267.npz'
    ws=chain(path,right+1)
    vs=local_vectors(ws,left)
    assert len(vs)==count
    states=[vertex(tuple(map(nn,v))) for v in vs]
    gs=[]; zero=nn(0)
    average=lambda k:sum((s[k] for s in states),zero)/count
    kavg=average(1); norms=average(3)
    assert norms<3 and kavg<4
    for v,s in zip(vs,states):
        assert sum(nn(a)**2 for a in v)<nn('0.994')**2
        g=s[2]
        gs.append(tuple(round(float(q.mid)*Q/count)/Q for q in g))
        assert all(abs(q/count-nn(F.from_float(a)))<nn(F(2,Q)) for a,q in zip(gs[-1],g))
    m,second=approx_tensor(ws,gs,left)
    mu=bounded(m,F(1,10000)); var=nn(second)+nn('0.0001')-mu**2
    assert var>0
    sign=1 if p==2 else -1
    e=nn(short_radius(p))
    # Operator rounding, template-to-true readout, and finite-to-half-line costs.
    upper=sign*average(0)+nn('.000005')*norms+nn('1e-8')+2*e*iv.sqrt(var)+e**2*(norms-sign*mu+nn('1e-8'))
    if sign==1: upper+=2*kavg*(e+nn('.00003'))**2
    pads=[]
    for j in range(left,right+1):
        vol=min(cf.volume(114,j,time,p,b=b) for b in (6,7,8))
        pads.append(2*binary_entropy(ceilD(vol))[1])
    upper+=nn(sum(pads,F(0))/count)
    # Evaluate the marginal-only theorem on the true reference marginal, using a ball
    # containing the outward readout from the dyadic contraction on each coordinate.
    local=[vertex(tuple(bounded(a,F(5,10**6)) for a in v)) for v in vs]
    marginal=root_bound(sum(s[5] for s in local)/count,sum(s[6] for s in local)/count**2)
    return upper,iv.sqrt(var),marginal,average(7),e

@cache
def one_site_hint(t,d):
    r=proof(t,d,F(0),210)
    return F(r[4])

def marginal_block(p,t,left,right):
    """Uniform shell checked using one and the same finite reference for this p."""
    rows=[choose(p,t,d) for d in range(left,right+1)]
    e,branch,row,_=rows[0]
    assert all(er==e and br==branch and r==row for er,br,r,_ in rows)
    es=nn(e);n=len(rows);s=1 if p==2 else -1
    states=[];pad=F(0)
    for d in range(left,right+1):
        z=bounded(1-2*F(row[f'y{d}']),F(2,10**6))
        b=bounded(2*F(row[f'u{d}']),F(2,10**6))
        states.append(vertex((b,nn(0),z)))
        vol=min(cf.volume(114,d,t,p,b=k) for k in (6,7,8))
        pad+=cf.entropy_padding(row,p,d,e,vol)
    avg=lambda k:sum(s[k] for s in states)/n
    sd=root_bound(avg(5),avg(6)/n)
    u=s*avg(0)+2*es*sd+es**2*(avg(3)-s*avg(4))+nn(pad/n)
    if s==1: u+=2*avg(1)*es**2
    return u,sd,avg(7),branch

def main():
    with (here/'shell_audit.csv').open('w',newline='') as out:
        w=csv.writer(out); w.writerow(['time','sites','p_numerator','reference','sd_upper','sd_marginal_upper','signed_entropy_upper','mean_lambda_upper'])
        for p in (2,1):
            v,s,m,l,e=exact_block(p,18,28)
            w.writerow([str(time),'18-28',p,'short',upper_text(s),upper_text(m),upper_text(v),upper_text(l)])
            print('short',p,'sd',upper_text(s),'marginal',upper_text(m),'upper',upper_text(v),'e',upper_text(e),flush=True)
        for t in (F(120),time,F(135)):
            for a,b in ((18,35),(28,30)):
                for p in (2,1):
                    u,sd,l,branch=marginal_block(p,t,a,b)
                    w.writerow([str(t),f'{a}-{b}',p,branch,'',upper_text(sd),upper_text(u),upper_text(l)])
            out.flush()
    core=sum(exact_block(p,18,28)[0] for p in (2,1))
    outer=[one_site_hint(time,j) for j in range(29,36)]
    all_single=[one_site_hint(time,j) for j in range(18,36)]
    total=(11*core+nn(sum(outer,F(0))))/18
    with (here/'shell_signed.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(['sites','method','G_mean_upper'])
        w.writerow(['18-28','joint',upper_text(core)]);w.writerow(['29-35','single',decimal(up(sum(outer,F(0))/7))])
        w.writerow(['18-35','single',decimal(up(sum(all_single,F(0))/18))]);w.writerow(['18-35','combined',upper_text(total)])
        for j,g in zip(range(29,36),outer):w.writerow([str(j),'single',decimal(g)])
    print('core',upper_text(core),'outer',decimal(up(sum(outer,F(0))/7)),'single',decimal(up(sum(all_single,F(0))/18)),'entire',upper_text(total),flush=True)
    assert total<0
if __name__=='__main__': main()
