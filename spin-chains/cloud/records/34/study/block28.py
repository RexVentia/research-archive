"""Try to distinguish still farther sites with new radii and an existing three-site record."""
from retime import HERE,BASE,choose
from windows import F,cf,vol
from block import getQ,certificate,extremum,verify,nn,pack
import numpy as np
import json
from scipy.optimize import minimize
def main():
    site=28;t=F(135);cfg=[]
    for p in (2,1):
        e,source,row,_=choose(p,t,site)
        saved=json.loads((BASE/'results'/'block_135_28_final'/f'cfg_{p}.json').read_text())
        assert source==saved['source']
        r=saved['rho']
        rho=(np.array(r['re'])+1j*np.array(r['im']))*1e-13
        cfg.append((p,e,row,r,rho))
    q=getQ(3);pad=np.array([float(sum(cf.entropy_padding(row,p,d,e,vol(114,d,135,p)) for p,e,row,r,rho in cfg)) for d in range(site,site+3)])
    def fun(a):
        v=np.append(a,1-sum(a));return v@pad+sum((1 if p==2 else -1)*extremum(rho,q,v,float(e),1 if p==2 else -1) for p,e,row,r,rho in cfg)
    res=minimize(fun,[.55,.33],method='SLSQP',constraints=[{'type':'ineq','fun':lambda x:1-sum(x)}],bounds=[(0,1)]*2,options={'ftol':1e-12})
    w=list(np.round(np.append(res.x,1-sum(res.x))*100).astype(int))
    total=0;tail=F(0)
    for p,e,row,r,rho in cfg:
        ec=(int((e*10**6).__ceil__())+1)/10**6
        arg=certificate(rho,q,np.array(w)/sum(w),ec,1 if p==2 else -1)
        total+=verify(arg,r,p,trace_error=nn('0.00000010'),weights=[int(a) for a in w],checked_radius=e)
        for j,b in enumerate(w):
            tail+=F(int(b),int(sum(w)))*cf.entropy_padding(row,p,site+j,e,vol(114,site+j,135,p))
    print([int(a) for a in w],pack(total+nn(tail.numerator)/nn(tail.denominator)))
if __name__=='__main__':main()
