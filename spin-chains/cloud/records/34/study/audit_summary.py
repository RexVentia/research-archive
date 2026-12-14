"""Verify the published outward rounded bounds, time cover, and global signs from CSV."""
import csv
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent
def table(name):
    with (here/name).open() as f:return list(csv.DictReader(f))
def spans(rows,start,end):
    chosen=[r for r in rows if F(r['right'])>start and F(r['left'])<end]
    assert chosen and F(chosen[0]['left'])<=start and F(chosen[-1]['right'])>=end
    assert all(F(a['right'])==F(b['left']) for a,b in zip(chosen,chosen[1:]))
    return chosen
def run():
    windows=table('moving_windows.csv')
    assert [(F(r['start']),F(r['end']),int(r['nodes'])) for r in windows]==[(127,137,217),(130,140,211)]
    for r,z in zip(windows,('-0.00842','-0.00413')):assert F(r['average_upper'])<=F(z)
    cells=table('d27_cells.csv')
    for lo,hi,m in [('132','132.25','-0.00168'),('134.5','135','-0.00113'),('134.75','135','-0.00408')]:
        assert max(F(r['G_upper']) for r in spans(cells,F(lo),F(hi)))<=F(m)
    first_negative=next(F(r['left']) for r in cells if F(r['G_upper'])<0)
    assert first_negative==F(37907,288)
    pre=spans(table('first27_prefix.csv'),F(88),F('94.0245'))
    assert min(F(r['G_lower']) for r in pre)>0
    assert any(r['d']=='27' and r['theta']=='135' and F(r['G_upper'])<F('-.00781') for r in table('retimed_nodes.csv'))
    rows=table('order_window_sharp.csv')
    for d in range(18,25):
        rr=[r for r in rows if int(r['d'])==d]
        assert len(rr)==49
        assert all(F(r['theta'])==133+F(k,24) and F(r['halfwindow'])==F(1,48) for k,r in enumerate(rr))
        assert max(F(r['uA_minus_uB_upper']) for r in rr)<F('-.02531')
        assert max(F(r['normalized_upper']) for r in rr)<F('-.06863')
    r=next(z for z in table('four_copy.csv') if int(z['d'])==25)
    assert F(r['beta'])==F(9,10) and F(r['signed_sum_plus_sqrt_upper'])<=F('-.00986')
    print('Verified named d=27 real windows, first-time bracket, both d=26 means and seven simultaneous resource conversions.')
if __name__=='__main__':run()
