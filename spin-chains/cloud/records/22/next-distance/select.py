from pathlib import Path
import csv
from fractions import Fraction as F
from tables import scan, load

rows=[]
for na,nb,t,d,mode in (
    ('Anew','Bnew','67.5',20,'energy'),
    ('Afast','Bnew','71',20,'energy'),
    ('Afast','Bnew','74',20,'energy'),
    ('Aold','Bnew','74',20,'energy'),
    ('Aold','Bnew','74',20,'charge'),
    ('Anew','Bnew','74',20,'prior'),
    ('Anew','Bnew','75',21,'energy'),
    ('Anew','Bnew','79',21,'prior'),
    ('Anew','Bnew','83',22,'energy'),
    ('Anew','Bnew','84',22,'prior'),
    ('Anew','Bnew','86',22,'prior'),
    ('Anew','Bnew','88',23,'energy'),
):
    t=F(t)
    if t not in load(na)[2] or t not in load(nb)[2]:continue
    r=list(scan(na,nb,t,t,d,d,mode,120))[0]
    rows.append(r)
with (Path(__file__).parent/'selected.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['A','B','split','d','theta','G_lower','G_upper','E_A_upper','E_B_upper']);w.writerows(rows)
