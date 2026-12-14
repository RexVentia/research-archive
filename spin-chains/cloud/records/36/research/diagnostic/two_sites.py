from pathlib import Path
from fractions import Fraction as F
import sys,csv,os
evidence=Path(os.environ.get("XXX_EVIDENCE", str(Path(__file__).resolve().parent.parent/"latest_evidence"))).resolve()
sys.path.insert(0,str(evidence/"baseline"/"work"))
from windows import single
w=csv.writer(sys.stdout);w.writerow(['d','theta','G_lower','G_upper','A_source','B_source'])
for d,t in [(13,F(103,2)),(14,F(52))]:
    a,b=[single(p,t,d,48,True) for p in (2,1)]
    low=a[0]-b[1];high=a[1]-b[0];assert high<0
    w.writerow([d,t,F((low*10**8).__floor__(),10**8),F((high*10**8).__ceil__(),10**8),a[2],b[2]])
