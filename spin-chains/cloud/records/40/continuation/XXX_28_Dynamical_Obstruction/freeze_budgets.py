"""Re-extract the exact rational inputs from the earlier error-budget archive."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json,os,sys
here=Path(__file__).resolve().parent;root=here.parents[1]
base=Path(os.environ.setdefault('XXX_BASE',str(root/'large'))).resolve()
sys.path.insert(0,os.environ.get('XXX_STUDY',str(root/'original/research/latest_evidence/study')))
from retime import err,segment_gain,cf,degree
from lie_coeff import bound
from windows import sources

def run():
 blocks={};flows={}
 for seed in json.loads((here/'filters.json').read_text()):
  t,p,typ=seed['t'],seed['p'],seed['source'];fn=base/'results'/f'block_{t}_27_final'/f'cfg_{p}.json'
  graph=json.loads(fn.read_text());assert graph['source']==typ
  data=err(p,typ,F(t),True)-segment_gain(p,typ,F(t))
  blocks[f'{t}_{p}']=dict(source=typ,radius=str(data),rho=graph['rho'],archive_relative=str(fn.relative_to(base)),sha256=sha256(fn.read_bytes()).hexdigest())
 for p in (2,1):
  source='ext130' if p==2 else 'new';_,n,rs,_=next(z for z in sources(p,True) if z[0]==source)
  tab=[]
  for t in sorted(rs):
   if 134<=t<=135:
    s=rs[t];tab.append([str(t),str(err(p,source,t,True)-segment_gain(p,source,t)),s['discard_error'],s['range_error']])
  flows[str(p)]=dict(source=source,node_rows=tab,one_unit_state_specific_split=str(cf.sharp(114,24,F(1),F(p,4))))
 coef={str(k):str(bound(114,k) if k in (2,3) else degree(k)) for k in range(2,8)}
 return dict(notes='radii, generator coefficients and state-specific split are existing certified budgets; see audit sources',blocks=blocks,flows=flows,operator_coefficients=coef)
if __name__=='__main__':
 out=here/'source_extract.json';value=run()
 if out.exists():assert value==json.loads(out.read_text()),'published extraction differs';print('Archived inputs match the frozen extraction.')
 else:out.write_text(json.dumps(value,indent=1)+'\n')
