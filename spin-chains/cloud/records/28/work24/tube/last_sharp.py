"""Repeat the final quarter-time interpolation using the certified symmetric-sweep bound."""
import tempfile, shutil
from pathlib import Path
import cells,enhance
from sharp_gap import start,sharp
old=cells.folder
with tempfile.TemporaryDirectory() as scratch:
    target=Path(scratch)
    for f in old.glob('run_*_114_32_*.csv'):(target/f.name).symlink_to(f)
    cells.folder=target;enhance.folder=target
    cells.e0=lambda p,t:start(p)
    cells.energy_strang=lambda n,s,t,p,q:sharp(n,s,t,p)
    args=(100,114,32,58,46)
    cells.compute(*args);enhance.improve(*args)
    for stem in ('cells','enhanced'):shutil.copyfile(target/f'{stem}_100.csv',old/f'{stem}_100sharp.csv')
