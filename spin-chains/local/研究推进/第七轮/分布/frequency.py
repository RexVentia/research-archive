"""Positive spectral filters, fixed spatial intervals. Numerical diagnostics only."""
from common import *
g=np.array([1.912225,-.738814,.265597])
def test(rank,a,b,d,k,thin=False):
    # Each site is filtered independently before taking the entropy. For the
    # separate pair witness, j and j+1 carry equal weight on bond j.
    ds=np.arange(d,d+d//10+1)
    center=5*round(((ds.mean()+.5)/1.57)**2/5)
    step=10 if thin else 5
    ts=[t for t in range(step,1+min(max(i[0] for i in a),max(i[0] for i in b)),step)
        if all((t,j) in a and (t,j) in b and (t,j+1) in b for j in ds)]
    if (center,ds[-1]) not in a or (center,ds[-1]) not in b or not ts:return None
    w=weights(ts,center,d,k,width=step)
    assert max(abs(w-weights(ts,center,d,k,64,step)))<2e-12
    missing=max(0.,1-w.sum());assert w.sum()<1+1e-10
    u,v,vnext=[np.array([[r[t,j+shift] for j in ds] for t in ts]) for r,shift in [(a,0),(b,0),(b,1)]]
    pair=(.629698*u[:,:,3]+(v[:,:,:3]+vnext[:,:,:3])@g/2-2.177545).mean(1)
    # Missing time mass is filled with the maximally mixed state.
    u=u[:,:,:3];v=v[:,:,:3]
    x,y=[np.einsum('t,tdi->di',w,r) for r in (u,v)]
    x0,y0=[np.array([r[center,j][:3] for j in ds]) for r in (a,b)]
    e=C(y)-C(x);e0=C(y0)-C(x0)
    loss=4*h(1-missing) # trace distance <=missing/2 in each entropy
    return [rank,d,ds[-1],center,k,step,missing,e0.mean(),e.mean(),e.mean()-loss,np.abs(e-e0).mean(),np.maximum(e,0).mean(),w@(C(v)-C(u)).mean(1)-math.log(2)*missing,w@pair-4.875*missing]
if __name__=='__main__':
    out=[]
    for rank in tags:
        a,b=raw(rank,2),raw(rank,1)
        end=750 if rank==16 else 400
        assert max(t for t,d in a)==max(t for t,d in b)==end
        for k in (40,80,160,320):
            for d in range(12,43):
                for thin in (False,True):
                    z=test(rank,a,b,d,k,thin)
                    if z:out.append(z)
            tab=[r for r in out if r[0]==rank and r[4]==k and r[5]==5]
            print(rank,k,'filtered after tail',runs(r[1] for r in tab if r[9]>0),'pair',runs(r[1] for r in tab if r[-1]>0))
    save(D/'frequency.csv','rank first last center kappa step missing center_gap filtered_gap filtered_minus_tail mean_abs_diff filtered_positive_part averaged_gap_minus_tail pair_minus_tail',out)
