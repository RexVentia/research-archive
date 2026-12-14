"""Three adjacent sites. Read center tensors, propose weights, certify with interval matrices."""
from windows import *
import json, numpy as np
from math import ceil
from scipy.optimize import minimize
sys.path.insert(0,str(PRIOR/'new25-precision'))
from joint_dual import certificate,getQ,extremum
from spatial_verify import verify,nn,pack

def center_file(p,t):
    candidates=[]
    for key,start in [('new',100),('fast110',110),('fast120',120),('back135',135),('ext130',130)]:
        file=HERE/'refined'/(('back_' if key=='back135' else '')+f'state_{start}_{p}_{t}.npz')
        if not file.is_file():continue
        ss=next((x for x in sources(p,True) if x[0]==key and F(t) in x[2]),None)
        if ss:candidates.append((ss[3](ss[2][F(t)],F(t)),key,file,ss[2][F(t)]))
    return min(candidates,key=lambda x:x[0])

def read(file,d):
    Z=np.clongdouble;assert np.finfo(np.longdouble).eps<=2**-63
    dat=np.load(file);arr=[dat[f'arr_{j}'].astype(Z) for j in range(d+3)]
    assert max(max(a.shape) for a in arr)<=140 and .99<np.linalg.norm(arr[0])<1.01
    for a in arr[1:]:
        w=a.reshape(a.shape[0],-1)
        assert np.linalg.norm(w)<12 and np.linalg.norm(w@w.conj().T-np.eye(w.shape[0]))<2e-12
    E=np.ones((1,1),dtype=Z)
    for a in arr[:d]:
        u,v=a[:,0,:],a[:,1,:];E=u.conj().T@(E@u)+v.conj().T@(E@v)
        assert .99<E.trace().real<1.01 and np.linalg.norm(E)<1.01
    xx=[np.eye(arr[d].shape[0],dtype=Z)]
    for a in arr[d:]:
        xx=[v@a[:,s,:] for v in xx for s in (0,1)]
        assert max(np.linalg.norm(v) for v in xx)<12.1
    rho=np.array([[np.vdot(y,E@x) for y in xx] for x in xx]);assert .98<rho.trace().real<1.02;rho/=rho.trace()
    assert np.max(abs(rho-rho.conj().T))<1e-14
    return {'re':np.rint(rho.real*10**13).astype('int64').tolist(),'im':np.rint(rho.imag*10**13).astype('int64').tolist()}

def run(t,d,tag,replay):
    folder=OUT/f'block_{t}_{d}_{tag}';folder.mkdir(exist_ok=True);q=getQ(3);num=[2,1]
    cfg=[];mats=[]
    for p in num:
        if replay:
            graph=json.loads((folder/f'cfg_{p}.json').read_text());key=graph['source'];row=next(z[2][F(t)] for z in sources(p,True) if z[0]==key);e=err(p,key,F(t),True)
        else:
            e,key,file,row=center_file(p,t);graph={'source':key,'rho':read(file,d)}; (folder/f'cfg_{p}.json').write_text(json.dumps(graph)+'\n')
        cfg.append((p,e,key,row,graph))
        r=graph['rho'];mats.append((np.array(r['re'])+1j*np.array(r['im']))*1e-13)
    pad=np.array([float(sum(cf.entropy_padding(c[3],c[0],j,c[1],vol(114,j,int(t),c[0])) for c in cfg)) for j in range(d,d+3)])
    if not replay:
        def fun(x):
            w=np.append(x,1-sum(x));return float(w@pad)+extremum(mats[0],q,w,float(cfg[0][1]),1)-extremum(mats[1],q,w,float(cfg[1][1]),-1)
        if tag=='pair':
            from scipy.optimize import minimize_scalar
            fit=minimize_scalar(lambda f:fun(np.array([f,1-f])),bounds=(0,1),method='bounded')
            first=round(100*fit.x);w=[first,100-first,0]
        elif tag=='only':
            w=[100,0,0]
        else:
            result=minimize(fun,[.5,.3],method='SLSQP',constraints=[{'type':'ineq','fun':lambda x:1-sum(x)}],bounds=[(0,1)]*2, options={'ftol':1e-12})
            w=[int(v) for v in np.maximum(0,np.round(100*np.append(result.x,1-sum(result.x))))]
        (folder/'weights.json').write_text(json.dumps(w)+'\n')
    else:w=json.loads((folder/'weights.json').read_text())
    assert min(w)>=0 and sum(w)>0;sums=0;tail=F(0)
    for (p,e,key,row,graph),r in zip(cfg,mats):
        if not replay:
            ec=(int((e*10**6).__ceil__())+1)/10**6;arg=certificate(r,q,np.array(w)/sum(w),ec,1 if p==2 else -1);(folder/f'dual_{p}.json').write_text(json.dumps(arg)+'\n')
        else:arg=json.loads((folder/f'dual_{p}.json').read_text())
        sums+=verify(arg,graph['rho'],p,trace_error=nn('0.00000010'),weights=w,checked_radius=e)
        for j,wt in zip(range(d,d+3),w):tail+=F(wt,sum(w))*cf.entropy_padding(row,p,j,e,vol(114,j,int(t),p))
    total=sums+nn(tail.numerator)/nn(tail.denominator);print('sources',*[c[2] for c in cfg],'sites',d,d+1,d+2,'weights',w,'tail',float(tail),'upper enclosure',pack(total),flush=True)
    return total
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],len(sys.argv)>4)
