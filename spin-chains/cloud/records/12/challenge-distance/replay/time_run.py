"""Launch a solver, validate its exit and record its resource usage using Linux wait4."""
import datetime
import json
import os
from pathlib import Path
import sys
import time
if len(sys.argv)!=2 or sys.argv[1] not in ('2','4'):
    raise SystemExit('usage: python time_run.py 2|4')
p=sys.argv[1]
cap={'2':'3000000','4':'1400000'}[p]
opts=['./adaptive',p,cap,cap,'146',f'train_p{p}.csv']
t=time.monotonic()
utc=datetime.datetime.now(datetime.timezone.utc).isoformat()
child=os.fork()
if child==0:
    stream=os.open(f'train_p{p}.log',os.O_TRUNC|os.O_WRONLY|os.O_CREAT,0o600)
    os.dup2(stream,2)
    os.execv(opts[0],opts)
_,status,res=os.wait4(child,0)
code=os.waitstatus_to_exitcode(status)
report={'command':opts,'started_utc':utc,'exit_code':code,
        'wall_seconds':time.monotonic()-t,'user_cpu_seconds':res.ru_utime,
        'system_cpu_seconds':res.ru_stime,'maximum_resident_kib':res.ru_maxrss}
Path(f'time_p{p}.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report))
raise SystemExit(code if code>0 else int(bool(code)))
