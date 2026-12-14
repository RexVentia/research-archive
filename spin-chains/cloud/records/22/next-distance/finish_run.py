"""Complete the originally launched T=88 witness grid as its last raw row arrives."""
from datetime import datetime
from pathlib import Path
from fractions import Fraction as F
import subprocess,csv,sys,time
root=Path(__file__).resolve().parent
a=root/'run_2_102_86_58.csv';b=root/'run_1_102_86_48.csv'
def last(path):
    with path.open() as f:
        rows=list(csv.DictReader(f))
    return F(rows[-1]['t'])
while min(last(a),last(b))<88:
    time.sleep(15)
for args in [('front_grid.py','77.5','88','charge'),('front_summary.py','88'),('select.py',)]:
    subprocess.run([sys.executable,str(root/args[0]),*args[1:]],check=True)
print('final theta',last(a),last(b))
for f in [root/'front_summary.csv',*sorted(root.glob('common20_*.csv'))]:
    print(f.name);print(f.read_text())
