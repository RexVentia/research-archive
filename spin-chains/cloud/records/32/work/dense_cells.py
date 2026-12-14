"""Continuous half-line bounds for d=26 from the two dense short replays at 120."""
from windows import *

def go(d=26,pieces=300,start=120):
    names={2:'dense120',1:'dense120'} if start==120 else {2:'ext130',1:'fine130'}
    dense={p:next(z for z in sources(p,True) if z[0]==names[p])[2] for p in (2,1)}
    T=sorted((set(dense[1])&set(dense[2]))|{F(start)});assert all(v-u==F(1,24) for u,v in zip(T,T[1:]))
    g={t:single(2,t,d,pieces,True)[1]-single(1,t,d,pieces,True)[0] for t in T}
    out=[]
    for l,r in zip(T,T[1:]):
        h=r-l;K=lower_curvature(l,r,d,True);assert K is not None and K>0
        lval,rval=g[l],g[r];vertex=F(1,2)+(rval-lval)/(K*h*h)
        for i in range(16):
            a,b=F(i,16),F(i+1,16);s=min(b,max(a,vertex));high=(1-s)*lval+s*rval+K*h*h*s*(1-s)/2
            out.append([l+h*a,l+h*b,cf.core.outward(high,True,10**10)])
    with (OUT/('dense26.csv' if start==120 else 'late26.csv')).open('w') as f:
        w=csv.writer(f);w.writerow(['left','right','halfline_G_upper']);w.writerows(out)
    for margin in map(F,('0','.001','.002','.004','.006')):
        zones=[];cur=None
        for a,b,z in out:
            if F(str(z)) < -margin:
                if cur and cur[1]==a:cur[1]=b;cur[2]=max(cur[2],z)
                else:cur=[a,b,z];zones.append(cur)
            else:cur=None
        print('margin',margin,[(str(a),str(b),z) for a,b,z in zones],flush=True)
if __name__=='__main__':go(start=int(sys.argv[1]) if len(sys.argv)>1 else 120)
