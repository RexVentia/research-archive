"""Interpolate finite-chain lower entropy bounds at 0.1-spaced centers, then restore the halfline."""
import csv,sys
from fractions import Fraction as F
from confirm import branch, folder, core, volume, entropy_padding
from sprint_interval import M2, atanh_up
from bell_sites import mixed_coord
from decide import sqrtb

def verify(site,first,stop,pieces,path):
    dt=F(1,10)
    def combined(p):
        rows,rr=branch(75,p)
        if stop<=88:return rows,rr
        extra,ss=branch(88,p)
        return {**rows,**extra},lambda r,t:rr(r,t) if t<=88 else ss(r,t)
    a={p:combined(p) for p in (1,2)}
    masses={p:M2(F(p,4)) for p in (1,2)}
    nodes={}
    times=sorted(t for t in set(a[1][0])&set(a[2][0]) if first<=t<=stop)
    with (folder/path).open('w') as fp:
        w=csv.writer(fp);w.writerow(['d','left','right','rA_upper','rB_upper','G2_upper','G_lower','volume_padding'])
        for t in times:
            bounds={}
            for p in (1,2):
                rows,rad=a[p];row=rows[t];e=rad(row,t)
                core.fine.radius=lambda _r,_n,_s:e
                bounds[p]=core.fine.asym(row,114,30,site,pieces=pieces)
            nodes[t]=bounds[2][0]-bounds[1][1]
            l=t-dt
            if l not in nodes:continue
            rc={};allow=F(0)
            for p in (1,2):
                rows,rad=a[p];half=dt/2*sqrtb(F(p,4)*(1-F(p,4)))[1]
                # Densest endpoint is at most dt/2 distant. Take the worse endpoint's purity bound.
                c=min(mixed_coord(rows[z],site,rad(rows[z],z)+half)[0] for z in (l,t))
                rc[p]=min(F(1),sqrtb(1-c*c)[1])
                vol=volume(114,site,F((t*32).__ceil__(),32),p)
                allow+=max(entropy_padding(rows[z],p,site,rad(rows[z],z)+half,vol) for z in (l,t))
            if max(rc.values())>=1:raise ValueError('exhausted radius')
            fA,fB=atanh_up(rc[2]),atanh_up(rc[1])
            # Upper curvature G'' requires Var(A), with the qubit coherence Hessian positive.
            K=masses[2]*fA+masses[1]*fB+fA/rc[2]
            slope=(nodes[t]-nodes[l])/dt
            # The sharp lower interpolant is a convex quadratic with its endpoints fixed.
            at=min(dt,max(F(0),dt/2-slope/K))
            lo=nodes[l]+slope*at-K*at*(dt-at)/2-allow
            w.writerow([site,l,t,*[core.outward(x,True) for x in (rc[2],rc[1],K)],core.outward(lo,False),core.outward(allow,True,10**16)]);fp.flush()

if __name__=='__main__':
    verify(int(sys.argv[1]),F(sys.argv[2]),F(sys.argv[3]),int(sys.argv[4]),sys.argv[5])
