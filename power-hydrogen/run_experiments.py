"""Reproduce the preregistered annual comparisons and sensitivity analyses."""
from model import *
import csv, platform, hashlib, scipy, matplotlib, highspy
from scipy.optimize._highspy import _core as scipy_highs
RESULTS=ROOT/'results';RESULTS.mkdir(exist_ok=True)
def write(name, rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (RESULTS/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def run(label,d,cfg=None,**kw):
    r=solve(d,cfg,**kw)
    if label.startswith('B1') and r['success']:
        bestcost=r['cost_yuan']
        r=solve(d,cfg,**(kw|{'objective':'min_peak','cost_limit':bestcost+.01}))
        r['primary_optimal_cost_yuan']=bestcost
    r['label']=label
    print(label,d.get('year'),r['success'],round(r.get('cost_yuan',0)),flush=True)
    assert r['success'] or r['status']==2, r
    if r['success']:
        assert r['h_balance_max_kg']<1e-4 and r['min_grid_mw']>-1e-6 and r['cap_violation_mw']<1e-6,r
    return r

def main():
    years={year:load_data(year) for year in range(2021,2026)}
    annual=[];weather=[];frontier=[];sensitivity=[];boundary=[];minima=[]
    for year,d in years.items():
        _,peak,_=tariff(d['dates'])
        pv=12.5*d['cf']
        weather.append(dict(year=year,hours=len(pv),ghi_kwhm2=sum(d['ghi'])/1000,gti_kwhm2=sum(d['gti'])/1000,pv_gwh=sum(pv)/1000,pv_cf=np.mean(d['cf']),pv_peak_share=sum(pv[peak])/sum(pv),zero_peak_utilization_ceiling=np.mean(np.where(peak,np.minimum(10.,pv),10.))/10))
        for name,h,const,cap in [('B0',0.,True,None),('B1_H200',200.,False,None),('B2_H200_G3p3',200.,False,3.3),('B1_H500',500.,False,None),('B2_H500_G0',500.,False,0.),('B1_H600',600.,False,None),('B2_H600_G0',600.,False,0.),('B1_H800',800.,False,None)]:
            annual.append(run(name,d,{'storage_kg':h},constant=const,peak_cap=cap,save=f'results/dispatch/{year}_{name}.csv' if year==2025 else None))
        for util in [.45,.55,.60,.65,.675,.70,.725,.75,.80]:
            demand=util*10*1000/55
            for cap in [0.,1.,2.]:
                h=inventory_bound(pv,peak,demand,10.,55.,cap)
                boundary.append(dict(year=year,utilization=util,demand_kgph=demand,peak_cap_mw=cap,min_storage_kg=h,min_storage_demand_hours=h/demand,annual_capacity_feasible=bool(np.isfinite(h))))
    d=years[2025]
    for h in [0,100,200,300,400,450,500,550,600,700,800,1000,1200]:
        base=run('B1',d,{'storage_kg':float(h)})
        base['opportunity_cost_yuan']=0.;frontier.append(base)
        for cap in [4.4,3.3,2.2,1.1,0.]:
            r=run('B2',d,{'storage_kg':float(h)},peak_cap=cap)
            if r['success']: r['opportunity_cost_yuan']=max(0.,r['cost_yuan']-base.get('primary_optimal_cost_yuan',base['cost_yuan'])); assert r['cost_yuan']-base.get('primary_optimal_cost_yuan',base['cost_yuan'])>-.1
            frontier.append(r)
    write('annual_comparison.csv',annual);write('weather_summary.csv',weather);write('cost_frontier.csv',frontier);write('capacity_boundary.csv',boundary)
    configs=[('sec',v,{'sec_kwhkg':v}) for v in [50.,52.,60.]]+ [('pv_capacity',v,{'pv_mw':v}) for v in [5.,10.,15.,20.]]+[('energy_base',v,{'base_yuankwh':v}) for v in [.15,.35]]+[('pv_opportunity',v,{'pv_yuankwh':v}) for v in [0.,.05,.12]]+[('ramp',v,{'ramp_fraction':v}) for v in [.2,.5]]+[('hydrogen_loss',v,{'loss_per_hour':v}) for v in [.0001]]
    for factor,value,cfg in configs:
        for h in [200.,500.,600.]:
            c=cfg|{'storage_kg':h}; b=run('B1',d,c);b.update(factor=factor,value=value);sensitivity.append(b)
            cap=3.3 if h==200 else 0.
            r=run('B2',d,c,peak_cap=cap);r.update(factor=factor,value=value)
            if r['success']:r['opportunity_cost_yuan']=max(0.,r['cost_yuan']-b.get('primary_optimal_cost_yuan',b['cost_yuan']))
            sensitivity.append(r)
    for ramp in [None,.5,.2]:
        r=run('min_storage',d,{'ramp_fraction':ramp},peak_cap=0.,objective='min_storage'); minima.append(r)
    # Cross-year capacity formula checked independently by LP in selected demanding cases.
    for util in [.55,.65,.70]:
        dem=util*10*1000/55
        r=run('min_storage_high_demand',d,{'demand_kgph':dem},peak_cap=0.,objective='min_storage');r['utilization']=util
        r['analytical_storage_kg']=inventory_bound(12.5*d['cf'],tariff(d['dates'])[1],dem);minima.append(r)
    write('sensitivity.csv',sensitivity);write('minimum_storage_lp.csv',minima)
    manifest=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,scipy_embedded_highs='.'.join(str(getattr(scipy_highs,'HIGHS_VERSION_'+part)) for part in ['MAJOR','MINOR','PATCH']),installed_highspy=highspy.Highs().version(),input_sha256=hashlib.sha256((ROOT/'data/weather_hourly.csv').read_bytes()).hexdigest(),base_parameters=DEFAULT,all_successful_solutions_checked=True)
    (RESULTS/'runtime_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    print('COMPLETE',len(annual),len(frontier),len(sensitivity),len(boundary),flush=True)

if __name__=='__main__':main()
