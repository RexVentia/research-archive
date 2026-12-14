"""Package complete replays, excluding ephemeral executables and exploratory runs."""
from pathlib import Path
import zipfile,hashlib
p=Path(__file__).resolve().parent
items=['README.md','archive.py','observable_transfer.py','audit_inputs.py','build.sh','spin.cpp','replay.py','final_suffix.py','roundcheck.py','phase.cpp','phase.txt','refined_sites.csv','local_bounds.py','costs.log','costs.csv']
items+=sorted(str(i.relative_to(p)) for i in (p/'parent').rglob('*') if i.is_file() and '__pycache__' not in i.parts)
items.extend(x.name for x in p.glob('exact_suffix*.csv'))
items.extend(x.name for x in p.glob('entropy_witness*.csv'))
items.extend(x.name for x in p.glob('prefix_budget*.csv'))
items.extend(x.name for x in p.glob('observable_transfer*.csv'))
for k in 'AB':
    items.extend([k+'_verified.bin',k+'.log',k+'.csv',k+'s195.dat',k+'suf.bin',k+'suf.csv',k.lower()+'suf.log',k.lower()+'pre.log'])
    for suffix in ('52suf.bin','52suf.csv','52suf.log'):
        if (p/'exact_suffix52.csv').exists():items.append(k+suffix)
    items.append('D24_h05_p'+('50' if k=='A' else '25')+'.csv.gz')
with zipfile.ZipFile(p/'evidence.zip','w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for item in items:z.write(p/item,item)
    z.writestr('SHA256SUMS',''.join(hashlib.sha256((p/i).read_bytes()).hexdigest()+'  '+i+'\n' for i in items))
