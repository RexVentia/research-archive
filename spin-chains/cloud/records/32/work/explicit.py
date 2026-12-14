"""Replay one fixed named-site closed-window certificate with preselected trajectory sources."""
from windows import *

def run(spec):
    ans=[];t=F(spec['theta']);half=F(spec['halfwidth']);d=spec['d']
    for p,tag in [(2,spec['A']),(1,spec['B'])]:
        _,n,rows,rad=next(z for z in sources(p,True) if z[0]==tag);assert n==114
        ans.append((rows,rad))
    return cf.calculate(*ans,t,d,half,spec['pieces'])
if __name__=='__main__':
    import json
    entries=json.loads((OUT/'named_cases.json').read_text())
    for s in entries:
        row=run(s);print(s['A'],s['B'],row,flush=True)
        assert F(str(row[4]))<=F(s['claimed_upper'])<0
