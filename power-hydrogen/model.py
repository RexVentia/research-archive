"""Hourly photovoltaic-electrolysis inventory LP. MW, MWh, kg, CNY.

Storage variable is electricity-equivalent MWh. PV has a constant opportunity
cost, and all PV not used for electrolysis is assumed exportable. Grid and PV
are separately accounted for; this is not a certified all-renewable H2 model.
"""
from pathlib import Path
import sys, json, time
ROOT = Path(__file__).resolve().parent
if (ROOT/'.deps').exists(): sys.path.insert(0, str(ROOT/'.deps'))
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack

DEFAULT = dict(power_mw=10., pv_mw=12.5, demand_kgph=100., sec_kwhkg=55.,
               storage_kg=600., base_yuankwh=.25, fixed_yuankwh=.10,
               pv_yuankwh=.10, ramp_fraction=None, loss_per_hour=0.)

def tariff(dates, base=.25, fixed=.10):
    hour=np.array([int(str(t)[11:13]) for t in dates])
    month=np.array([int(str(t)[5:7]) for t in dates])
    peak=((hour>=8)&(hour<11))|((hour>=19)&(hour<24))
    valley=((hour>=4)&(hour<8))|((hour>=13)&(hour<17))
    mult=np.ones(len(dates)); mult[peak]=1.75;mult[valley]=.25
    deep=(month>=5)&(month<=8)&(hour>=14)&(hour<16)
    sharp=(np.isin(month,[1,11,12])&(hour>=19)&(hour<21))|((month==7)&(hour>=21)&(hour<23))
    mult[deep]=.10;mult[sharp]=2.
    return 1000*(base*mult+fixed),peak,mult

def load_data(year):
    import csv
    with (ROOT/'data'/'weather_hourly.csv').open(encoding='utf-8-sig') as f:
        rows=[r for r in csv.DictReader(f) if r['timestamp_bjt'].startswith(str(year))]
    dates=np.array([r['timestamp_bjt'] for r in rows])
    temp=np.array([float(r['temp_c']) for r in rows])
    gti=np.array([float(r['gti_wm2']) for r in rows])
    ghi=np.array([float(r['ghi_wm2']) for r in rows])
    # Simple NOCT temperature correction, not the full PVWatts implementation.
    tcell=temp+(45.-20.)/800.*gti
    cf=np.clip(.86*(gti/1000.)*(1.-.004*(tcell-25.)),0.,1.)
    assert np.isfinite(cf).all() and len(cf) in [8760,8784]
    return dict(year=year,dates=dates,cf=cf,gti=gti,ghi=ghi,temp=temp)

def inventory_bound(pv, peak, demand=100., power=10., sec=55., cap=0.):
    """Minimum cyclic inventory with freely dispatchable production <= qmax.
    A cyclic maximum-subarray sum of deficits is exact when total deficit<=0.
    Returns infinity if annual production capacity is insufficient.
    """
    qmax=np.where(peak, np.minimum(power,pv+cap),power)*1000/sec
    deficit=demand-qmax
    if deficit.sum()>1e-6: return float('inf')
    # Maximum nonempty circular subarray: max(normal max, total-normal min).
    max_end=max_sum=min_end=min_sum=float(deficit[0])
    for x in deficit[1:]:
        max_end=max(float(x),max_end+x); max_sum=max(max_sum,max_end)
        min_end=min(float(x),min_end+x); min_sum=min(min_sum,min_end)
    return max(0.,float(max_sum),float(deficit.sum()-min_sum))

def solve(data, cfg=None, peak_cap=None, constant=False, save=None,
          objective='cost', initial_kg=None, final_kg=None, cost_limit=None):
    c=DEFAULT|(cfg or {}); n=len(data['cf']); ix=np.arange(n)
    pv=c['pv_mw']*np.array(data['cf']); prices,peak,_=tariff(data['dates'],c['base_yuankwh'],c['fixed_yuankwh'])
    demand=c['demand_kgph']*c['sec_kwhkg']/1000
    hcap=c['storage_kg']*c['sec_kwhkg']/1000
    if constant and demand>c['power_mw']+1e-10:
        return dict(success=False,status=2,message='Constant demand exceeds installed power',year=data.get('year'),**c,peak_cap=peak_cap,constant=constant,objective=objective)
    # [electrolyser MW, solar to electrolysis MW, inventory MWh]
    obj=np.r_[prices,1000*c['pv_yuankwh']-prices,np.zeros(n)]
    cost_vector=obj.copy()
    extra=1 if objective in ['min_storage','min_peak'] else 0
    if extra: obj=np.r_[np.zeros(3*n),1.]
    rows=np.r_[ix,ix,ix]; cols=np.r_[ix,2*n+ix,2*n+(ix-1)%n]
    vals=np.r_[-np.ones(n),np.ones(n),-(1-c['loss_per_hour'])*np.ones(n)]
    beq=np.full(n,-demand)
    if initial_kg is not None:
        vals[-n]=0.
        beq[0]=(1-c['loss_per_hour'])*initial_kg*c['sec_kwhkg']/1000-demand
    aeq=coo_matrix((vals,(rows,cols)),shape=(n,3*n+extra)).tocsr()
    # solar used <= electrolyser power, equivalent to grid import >=0.
    rr=list(np.repeat(ix,2));cc=list(np.column_stack([ix,n+ix]).ravel());vv=list(np.tile([-1.,1.],n));bb=[0.]*n
    row=n
    if peak_cap is not None:
        for t in ix[peak]:rr.extend([row,row]);cc.extend([int(t),int(n+t)]);vv.extend([1.,-1.]);bb.append(peak_cap);row+=1
    if c['ramp_fraction'] is not None:
        for t in ix:
            last=(t-1)%n
            if initial_kg is not None and t==0: continue
            for sign in [1.,-1.]:
                rr.extend([row,row]);cc.extend([int(t),int(last)]);vv.extend([sign,-sign]);bb.append(c['ramp_fraction']*c['power_mw']);row+=1
    if objective=='min_storage':
        for t in ix:rr.extend([row,row]);cc.extend([int(2*n+t),3*n]);vv.extend([1.,-1.]);bb.append(0.);row+=1
    if objective=='min_peak':
        for t in ix[peak]:rr.extend([row,row,row]);cc.extend([int(t),int(n+t),3*n]);vv.extend([1.,-1.,-1.]);bb.append(0.);row+=1
    if cost_limit is not None:
        nz=np.flatnonzero(cost_vector)
        rr.extend([row]*len(nz));cc.extend(nz.tolist());vv.extend((cost_vector[nz]/n).tolist());bb.append(cost_limit/n);row+=1
    aub=coo_matrix((vv,(rr,cc)),shape=(row,3*n+extra)).tocsr()
    bounds=[(demand,demand) if constant else (0.,c['power_mw'])]*n+[(0.,float(v)) for v in pv]+[(0.,None if objective=='min_storage' else hcap)]*n
    if final_kg is not None: bounds[-1]=(final_kg*c['sec_kwhkg']/1000,)*2
    if extra:bounds.append((0.,None))
    tic=time.time(); res=linprog(obj,A_ub=aub,b_ub=np.array(bb),A_eq=aeq,b_eq=beq,bounds=bounds,method='highs',options={'primal_feasibility_tolerance':1e-7,'dual_feasibility_tolerance':1e-7,'time_limit':180.})
    meta=dict(success=bool(res.success),status=int(res.status),message=res.message,seconds=round(time.time()-tic,4),year=data.get('year'),**c,peak_cap=peak_cap,constant=constant,objective=objective)
    if not res.success:return meta
    p=res.x[:n]; u=res.x[n:2*n]; s=res.x[2*n:3*n];g=p-u
    previous=np.r_[s[-1] if initial_kg is None else initial_kg*c['sec_kwhkg']/1000,s[:-1]]
    hbalance=s-(1-c['loss_per_hour'])*previous-p+demand
    meta.update(cost_yuan=float(prices@g+1000*c['pv_yuankwh']*sum(u)),grid_mwh=float(sum(g)),pv_used_mwh=float(sum(u)),pv_available_mwh=float(sum(pv)),electrolysis_mwh=float(sum(p)),hydrogen_kg=float(c['demand_kgph']*n),pv_share=float(sum(u)/sum(p)),peak_grid_mwh=float(sum(g[peak])),peak_grid_max_mw=float(max(g[peak])),all_grid_max_mw=float(max(g)),peak_electrolyser_mwh=float(sum(p[peak])),storage_used_kg=float((max(s)-min(s))*1000/c['sec_kwhkg']),h_balance_max_kg=float(max(abs(hbalance))*1000/c['sec_kwhkg']),electric_balance_max_mw=float(max(abs(p-u-g))),min_grid_mw=float(min(g)),power_max_mw=float(max(p)),cap_violation_mw=float(max(0.,max(g[peak])-peak_cap)) if peak_cap is not None else 0.,solver_objective=float(res.fun))
    if objective=='min_storage':meta['minimum_storage_kg']=float(res.x[-1]*1000/c['sec_kwhkg'])
    if objective=='min_peak':meta['minimum_peak_grid_mw']=float(res.x[-1]);meta['cost_limit_yuan']=cost_limit
    if save:
        import csv
        path=ROOT/save;path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f);w.writerow(['timestamp_bjt','pv_mw','price_yuanmwh','is_peak','electrolyser_mw','pv_used_mw','grid_mw','storage_end_kg','hydrogen_delivered_kg'])
            w.writerows(zip(data['dates'],pv,prices,peak.astype(int),p,u,g,s*1000/c['sec_kwhkg'],np.full(n,c['demand_kgph'])))
    return meta
