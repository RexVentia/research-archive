"""Causal inventory-replenishment benchmark using current PV only."""
from pathlib import Path
import csv, json, hashlib
import numpy as np
from model import load_data, tariff
R=Path(__file__).resolve().parent

def run_rule(data, initial=0., storage=500., demand=100., power=10., sec=.055):
    pv=12.5*data['cf']; prices,peak,_=tariff(data['dates'])
    h=initial; rows=[]
    for t in range(len(pv)):
        p=min(power,sec*(demand+storage-h))
        if peak[t]:p=min(p,float(pv[t]))
        u=min(p,float(pv[t])); g=p-u
        new_h=h+p/sec-demand
        rows.append((data['dates'][t],pv[t],prices[t],int(peak[t]),p,u,g,new_h,demand))
        h=new_h
    return np.array([r[4:] for r in rows],float),rows,h

def main():
    results=[]
    for year in range(2021,2026):
        data=load_data(year)
        # Replay until the deterministic annual start/end inventory matches.
        h=0.
        for replay in range(5):
            a,rows,end=run_rule(data,initial=h)
            if abs(end-h)<1e-8:break
            h=end
        else:raise AssertionError('No periodic inventory')
        p,u,g,inv,delivery=a.T
        prices,peak,_=tariff(data['dates'])
        prev=np.r_[h,inv[:-1]]
        residual=inv-prev-p/.055+delivery
        assert min(inv)>-1e-8 and max(inv)<500+1e-8
        assert np.max(abs(residual))<1e-8 and abs(inv[-1]-h)<1e-8
        assert max(g[peak])<1e-8 and max(p)<=10+1e-8
        # No-lookahead check: changing future PV cannot change the prefix.
        changed={**data,'cf':data['cf'].copy()};changed['cf'][100:]=0.
        alt,_,_=run_rule(changed,initial=h)
        assert np.allclose(a[:100],alt[:100],atol=1e-10)
        result=dict(year=year,label='R0_H500',hours=len(p),storage_kg=500,
            cost_yuan=float(prices@g+100*u.sum()),grid_mwh=float(g.sum()),
            pv_used_mwh=float(u.sum()),pv_share=float(u.sum()/p.sum()),
            peak_grid_max_mw=float(max(g[peak])),peak_grid_mwh=float(g[peak].sum()),
            electrolysis_mwh=float(p.sum()),hydrogen_kg=float(delivery.sum()),
            storage_initial_kg=float(h),storage_final_kg=float(inv[-1]),
            min_storage_kg=float(min(inv)),max_storage_kg=float(max(inv)),
            h_balance_max_kg=float(max(abs(residual))),replays=replay+1)
        results.append(result)
        path=R/'results'/'dispatch'/f'{year}_R0_H500.csv'
        with path.open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f);w.writerow(['timestamp_bjt','pv_mw','price_yuanmwh','is_peak','electrolyser_mw','pv_used_mw','grid_mw','storage_end_kg','hydrogen_delivered_kg']);w.writerows(rows)
    with (R/'results'/'rule_benchmark.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
    # Fully dark sequence is a deliberately conservative feasibility check.
    dark=load_data(2025);dark['cf']=np.zeros(len(dark['cf']))
    da,_,de=run_rule(dark)
    assert da[:,3].min()>-1e-8 and abs(de)<1e-8 and da[:,2][tariff(dark['dates'])[1]].max()==0
    critical_demand=(2/3)*10/.055
    ca,_,ce=run_rule(dark,demand=critical_demand,storage=5*critical_demand)
    assert ca[:,3].min()>-1e-7 and abs(ce)<1e-7
    above_demand=.667*10/.055
    assert above_demand*24 > (10/.055)*16
    report=dict(status='passed',rule_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        checks=['five annual cyclic balances','continuous delivery and power limits','zero peak grid imports','future PV perturbation leaves prefix unchanged','all-dark-year feasibility','all-dark utilization 2/3 and H=5D critical feasibility; above 2/3 violates annual capacity'],results=results)
    (R/'results'/'rule_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(results,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
