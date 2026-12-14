"""Search-free recomputation of the archived three-site witness at other times."""
from joint_dual import certificate,getrho,getQ,np
from spatial_verify import *
from block_read import read
from math import ceil
from later_explore import data,volume,entropy_padding
def main(t,kind,start,ww,regenerate=False):
    ds=list(range(start,start+3));ww=tuple(ww); Q=getQ(3);cfg=[];par=[]
    folder=here/f'block_{str(t).replace(chr(47),chr(105))}_{kind}_{start}'
    folder.mkdir(exist_ok=True)
    for p in [2,1]:
        path,e,row=data(t,p,kind)
        if regenerate:
            center=read(p,start=start,n=3,t=t,src=path)
            (folder/f'rho_{p}.json').write_text(json.dumps(center)+'\n')
            rho=getrho(p,ds,t,path)
            er=ceil(e*10**6)/10**6
            dual=certificate(rho,Q,np.array(ww)/sum(ww),er,1 if p==2 else -1)
            (folder/f'dual_{p}.json').write_text(json.dumps(dual)+'\n')
        else:
            center=json.loads((folder/f'rho_{p}.json').read_text())
            dual=json.loads((folder/f'dual_{p}.json').read_text())
        cfg.append(verify(dual,center,p,weights=ww,checked_radius=e))
        par.append(sum(F(w,sum(ww))*entropy_padding(row,p,d,e,volume(114,d,F(t),p)) for w,d in zip(ww,ds)))
    tail=sum(par);cap=sum(cfg)+nn(tail.numerator)/nn(tail.denominator)
    print('sites,weights',ds,ww,'padding',float(tail),'weighted upper',pack(cap),'radius',flush=True)
if __name__=='__main__':
    t,kind,start,ww,*flag=sys.argv[1:]
    main(F(t),kind,int(start),list(map(int,ww.split(','))),bool(flag))
