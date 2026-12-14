"""First-pass neighboring distance weighted gaps for completed short-grid data."""
from later_explore import *
for f in sorted(here.glob('prefix_2_*.npz')):
    k=int(f.stem.split('_')[-1]);t=F(k,2)
    if not (here/f'prefix_1_{k}.npz').exists():continue
    try:inputs=[data(t,p,'short') for p in [2,1]]
    except (FileNotFoundError,KeyError):continue
    ds=[26,27,28];rs=[getrho(p,ds,t,path) for p,(path,e,row) in zip((2,1),inputs)]
    q=getQ(3);w=np.array([15,10,7])/32
    vals=[extremum(r,q,w,float(e),s) for r,(_,e,_),s in zip(rs,inputs,[1,-1])]
    print(str(t),vals[0]-vals[1],*(float(z[1]) for z in inputs),flush=True)
