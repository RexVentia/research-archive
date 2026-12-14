"""Inventory-and-calendar dispatch with no photovoltaic input to production."""
from pathlib import Path
import csv,json,hashlib,math

ROOT=Path(__file__).resolve().parent
H=500.;D=100.;P=10.;SEC=.055;DT=1.

def tariff(timestamp):
    month=int(timestamp[5:7]);hour=int(timestamp[11:13])
    peak=8<=hour<11 or 19<=hour<24
    multiplier=1.75 if peak else .25 if 4<=hour<8 or 13<=hour<17 else 1.
    if 5<=month<=8 and 14<=hour<16:multiplier=.1
    if (month in [1,11,12] and 19<=hour<21) or (month==7 and 21<=hour<23):multiplier=2.
    return peak,1000*(.25*multiplier+.1)

def production_plan(dates,storage=H,demand=D,power=P,sec=SEC):
    """Only the calendar and previous inventory enter the production decision."""
    inventory=0.;plan=[]
    for timestamp in dates:
        peak,_=tariff(timestamp)
        production_power=0. if peak else min(power,sec*(demand+(storage-inventory)/DT))
        new_inventory=inventory+production_power*DT/sec-demand*DT
        plan.append((production_power,new_inventory))
        inventory=new_inventory
    return plan

def write_csv(path,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def main():
    with (ROOT/'data/weather_hourly.csv').open(encoding='utf-8-sig') as f:weather=list(csv.DictReader(f))
    with (ROOT/'results/annual_comparison.csv').open(encoding='utf-8-sig') as f:
        baseline={int(r['year']):float(r['cost_yuan']) for r in csv.DictReader(f) if r['label']=='B0'}
    results=[]
    for year in range(2021,2026):
        observed=[r for r in weather if r['timestamp_bjt'].startswith(str(year))]
        dates=[r['timestamp_bjt'] for r in observed]
        plan=production_plan(dates)
        rows=[];cost=0.;pv_used=0.;grid=0.;energy=0.;previous=0.;residual=0.
        for w,(power,inventory) in zip(observed,plan):
            timestamp=w['timestamp_bjt'];gti=float(w['gti_wm2']);temp=float(w['temp_c'])
            cell=temp+(45.-20.)/800.*gti
            pv=12.5*min(1.,max(0.,.86*gti/1000.*(1.-.004*(cell-25.))))
            used=min(pv,power);imports=power-used;peak,price=tariff(timestamp)
            cost+=(price*imports+100.*used)*DT
            pv_used+=used*DT;grid+=imports*DT;energy+=power*DT
            residual=max(residual,abs(inventory-previous-power*DT/SEC+D*DT));previous=inventory
            rows.append(dict(timestamp_bjt=timestamp,pv_mw=pv,price_yuanmwh=price,is_peak=int(peak),
                             electrolyser_mw=power,pv_used_mw=used,grid_mw=imports,
                             storage_end_kg=inventory,hydrogen_delivered_kg=D*DT))
        inv=[x[1] for x in plan];peak_rows=[r for r in rows if r['is_peak']]
        assert min(inv)>=-1e-8 and max(inv)<=H+1e-8 and abs(inv[-1])<1e-8
        assert residual<1e-8 and max(r['electrolyser_mw'] for r in peak_rows)==0.
        assert max(r['grid_mw'] for r in peak_rows)==0.
        assert math.isclose(energy,D*SEC*len(dates)*DT,abs_tol=1e-7)
        result=dict(year=year,label='R1_H500',hours=len(rows),storage_kg=H,cost_yuan=cost,
                    saving_percent=(1.-cost/baseline[year])*100,pv_used_mwh=pv_used,grid_mwh=grid,
                    pv_share=pv_used/energy,electrolysis_mwh=energy,hydrogen_kg=D*len(rows)*DT,
                    peak_electrolyser_max_mw=0.,peak_grid_max_mw=0.,peak_grid_mwh=0.,
                    storage_initial_kg=0.,storage_final_kg=inv[-1],min_storage_kg=min(inv),
                    max_storage_kg=max(inv),h_balance_max_kg=residual)
        results.append(result)
        write_csv(ROOT/'results/dispatch'/f'{year}_R1_H500.csv',rows)
    # The production interface has no weather argument. Test the structural boundary directly.
    dark_dates=[f'2025-01-{day:02d} {hour:02d}:00:00' for day in range(1,8) for hour in range(24)]
    critical_D=(2/3)*P/SEC
    critical=production_plan(dark_dates,storage=5*critical_D,demand=critical_D)
    assert min(h for _,h in critical)>-1e-7 and abs(critical[-1][1])<1e-7
    below=production_plan(dark_dates,storage=499.)
    assert min(h for _,h in below)<-.99
    write_csv(ROOT/'results/r1_benchmark.csv',results)
    report={'status':'passed','information_set':['hour/month tariff calendar','previous inventory'],
            'pv_enters_production_decision':False,'pv_role':'Ex-post allocation of electricity supply and cost only',
            'checks':['five years from empty initial inventory','hourly hydrogen balance and storage limits',
                      'zero peak electrolyser load and grid imports','annual delivered hydrogen and terminal restoration',
                      'all-dark critical utilization 2/3 construction','499 kg lower-bound failure'],
            'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'weather_sha256':hashlib.sha256((ROOT/'data/weather_hourly.csv').read_bytes()).hexdigest(),
            'results':results}
    (ROOT/'results/r1_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(results,ensure_ascii=False))

if __name__=='__main__':main()
