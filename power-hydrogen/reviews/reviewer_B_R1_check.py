"""Independent review of the new R1 supplement; no author imports."""
import csv,json,hashlib,ast
from pathlib import Path
R=Path(__file__).resolve().parents[1];OUT=R/'reviews'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
code=(R/'supplement_r1.py').read_text(encoding='utf-8');tree=ast.parse(code)
production=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='production_plan')
assert [a.arg for a in production.args.args]==['dates','storage','demand','power','sec']
ids={n.id for n in ast.walk(production) if isinstance(n,ast.Name)}
assert not ids.intersection({'pv','gti','weather','observed','cf'})
base={int(x['year']):float(x['cost_yuan']) for x in read(R/'results/annual_comparison.csv') if x['label']=='B0'}
results=[];max_match=0.
for year in range(2021,2026):
    rows=read(R/f'results/dispatch/{year}_R1_H500.csv')
    h=cost=0.;bad=0.;energy=0.;peakmax=0.
    for row in rows:
        stamp=row['timestamp_bjt'];hour=int(stamp[11:13]);month=int(stamp[5:7])
        peak=8<=hour<11 or 19<=hour<24
        p=0. if peak else min(10.,.055*(100+500-h))
        h+=p/.055-100
        max_match=max(max_match,abs(p-float(row['electrolyser_mw'])),abs(h-float(row['storage_end_kg'])))
        pv=float(row['pv_mw']);used=min(pv,p);grid=p-used
        price=537.5 if peak else 162.5 if 4<=hour<8 or 13<=hour<17 else 350.
        if 5<=month<=8 and 14<=hour<16:price=125.
        if (month in (1,11,12) and 19<=hour<21) or (month==7 and 21<=hour<23):price=600.
        max_match=max(max_match,abs(used-float(row['pv_used_mw'])),abs(grid-float(row['grid_mw'])),abs(price-float(row['price_yuanmwh'])))
        cost+=price*grid+100*used;energy+=p;bad=max(bad,max(0,-h,h-500))
        if peak:peakmax=max(peakmax,p,grid)
    assert bad<1e-7 and abs(h)<1e-7 and peakmax==0 and abs(energy-len(rows)*5.5)<1e-6
    results.append(dict(year=year,hours=len(rows),cost_yuan=cost,saving_percent=100*(1-cost/base[year]),final_inventory_kg=h,peak_power_and_grid_max_mw=peakmax,inventory_violation_kg=bad))
summary={int(r['year']):r for r in read(R/'results/r1_benchmark.csv')}
for r in results:
    assert abs(r['cost_yuan']-float(summary[r['year']]['cost_yuan']))<1e-6
    assert abs(r['saving_percent']-float(summary[r['year']]['saving_percent']))<1e-9
assert max_match<1e-7
report=dict(status='passed',scope='Independent R1-only review; no re-run of LP or prior R0',method='AST inspection confirms production_plan has no photovoltaic input; calendar/inventory-only trajectory independently reconstructed for all 43824 hours. Changing any ex-post photovoltaic supply cannot change these production and inventory values.',production_signature=[a.arg for a in production.args.args],maximum_reconstruction_error=max_match,results=results,script_sha256=hashlib.sha256((R/'supplement_r1.py').read_bytes()).hexdigest(),benchmark_sha256=hashlib.sha256((R/'results/r1_benchmark.csv').read_bytes()).hexdigest(),formula_requirement='p_t=0 for peak hours, otherwise min(P,epsilon*(D+(H-h_previous)/dt)); PV only splits electrical supply and computes cost',closed_comment='B1 supplemental computational requirement; text clarification still subject to final manuscript review')
(OUT/'reviewer_B_R1_check.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
