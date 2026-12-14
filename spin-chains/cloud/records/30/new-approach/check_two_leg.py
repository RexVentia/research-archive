"""Exact mixed derivatives of the Euclidean joint-subset representation."""
from fractions import Fraction as Q

def flip(x,k):
    return x ^ (((x>>k ^ x>>(k+1))&1)*(3<<k))

def step(vector,sites,marks):
    out=[Q(0)]*len(vector)
    for s,x in enumerate(vector):
        for i in range(sites-1):
            target=flip(s,i);out[target]+=x/2;out[s]-=x/2
        if marks:
            out[s|1]+=x;out[s]-=x
        elif s&1:
            out[s]-=x
    return out

def go():
    checks=0
    for n in range(1,6):
        N=2**n; configs=range(N)
        md=[[Q(int(x==0)) for x in configs]];amp=[[Q(1) for x in configs]]
        for _ in range(3):
            md.append(step(md[-1],n,True));amp.append(step(amp[-1],n,False))
        for p in [Q(1,4),Q(1,2)]:
            u=1-p
            for d in range(n):
                bit=1<<d
                for h1 in range(4):
                    for h2 in range(4):
                        ref=[Q(0)]*4;test=[Q(0)]*4
                        for s in configs:
                            if s&bit:continue
                            k=s.bit_count()
                            w=p**k*u**(n-1-k)
                            for i in range(2):
                                for j in range(2):
                                    ref[2*i+j]+=w*amp[h1][s|(i*bit)]*amp[h2][s|(j*bit)]
                        for s,x in enumerate(md[h1]):
                            if not x:continue
                            for t,y in enumerate(md[h2]):
                                if not y:continue
                                w=x*y*u**(((s|t)&~bit).bit_count())
                                for i in range(2):
                                    for j in range(2):
                                        if not ((i and s&bit) or (j and t&bit)):
                                            test[2*i+j]+=w
                        assert ref==test
                        checks+=1
    print(checks,'exact derivative tables, four entries in each.')
if __name__=='__main__':go()
