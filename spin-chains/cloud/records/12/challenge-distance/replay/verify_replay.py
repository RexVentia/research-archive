"""Validate independently repeated moment tables, cumulative errors, enclosures and logs."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
root=Path(__file__).resolve().parent
origin=root.parent
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def compare(pathname):
    old,new=origin/pathname,root/pathname
    assert old.read_bytes()==new.read_bytes(),f'byte mismatch: {pathname}'
    return {'size_bytes':new.stat().st_size,'sha256':digest(new)}
assert (root/'time_p2.json').exists() and (root/'time_p4.json').exists()
main={}
for p in ('2','4'):
    files={}
    for ext in ('csv','log'):
        name=f'train_p{p}.{ext}'
        files[name]=compare(name)
    rows=list(csv.DictReader((root/f'train_p{p}.csv').open()))
    bystep={}; retained={}
    for r in rows:
        key=(r['step'],r['d'])
        bystep.setdefault(key,set()).add(r['error_grid'])
    assert all(len(xs)==1 for xs in bystep.values())
    assert len(bystep)==7 and {int(k[0]) for k in bystep}=={8,65,108,128,140,146}
    stats=json.loads((root/f'time_p{p}.json').read_text())
    assert stats['exit_code']==0
    main[p]={'files':files,'timing':stats,'moment_rows':len(rows),'time_site_pairs':len(bystep)}
subprocess.run([sys.executable,str(origin/'verify.py'),'--tilt4',str(root/'train_p4.csv'),'--tilt2',str(root/'train_p2.csv'),'--output',str(root/'new_distances.csv')],check=True)
main['intervals']=compare('new_distances.csv')
main['source_sha256']=digest(origin/'adaptive.cpp')
main['verifier_sha256']=digest(origin/'verify.py')
main['binary_sha256']=digest(root/'adaptive')
main['compilation']=(root/'build.txt').read_text().splitlines()
(root/'replay_report.json').write_text(json.dumps(main,indent=2)+'\n')
print(json.dumps(main,indent=2))
