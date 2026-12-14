"""Additional v2 analyses using local frozen input data/results; no new LP solves.

Outputs binding cyclic intervals and two exact cost-accounting decompositions.
Neither decomposition is asserted to identify independent causal effects.
"""
from pathlib import Path
from collections import deque
from datetime import datetime, timedelta, timezone
import csv
import hashlib
import importlib.util
import json
import sys
import argparse
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT
OUT = ROOT / "results"
import numpy as np

spec = importlib.util.spec_from_file_location("frozen_local_model", SOURCE / "model.py")
model = importlib.util.module_from_spec(spec)
spec.loader.exec_module(model)
INPUTS = {SOURCE / "model.py", SOURCE / "data" / "weather_hourly.csv"}


def write_csv(name, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    INPUTS.add(path)
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def circular_max_interval(values):
    """O(T) maximum cyclic sum; ties: shortest interval, then earliest start.

    Eligible prefix starts are restricted to [0,T-1], lengths to [1,T].
    The empty interval is returned when no strictly positive deficit exists.
    Prefix sums use extended precision where the platform provides it.
    """
    x = np.asarray(values, dtype=np.longdouble)
    n = len(x)
    prefix = np.r_[np.longdouble(0), np.cumsum(np.r_[x, x], dtype=np.longdouble)]
    candidates = deque([0])
    best, begin, length = 0., 0, 0
    tie_tolerance = 1e-7
    for end in range(1, 2*n):
        while candidates and candidates[0] < end-n:
            candidates.popleft()
        start = candidates[0]
        val = float(prefix[end]-prefix[start])
        candidate_length = end-start
        if val > best+tie_tolerance or (
            val > 0 and abs(val-best) <= tie_tolerance
            and (length == 0 or (candidate_length, start) < (length, begin))
        ):
            best, begin, length = val, start, candidate_length
        if end < n:
            # Equal-prefix later starts yield the shortest tied interval.
            while candidates and prefix[candidates[-1]] >= prefix[end]:
                candidates.pop()
            candidates.append(end)
    indexes = np.arange(begin, begin+length) % n
    direct_sum = float(np.sum(x[indexes], dtype=np.longdouble))
    return dict(start_index=int(begin), hours=int(length),
                deficit_kg=direct_sum, crosses_year=bool(begin+length > n))


def check_interval_algorithm():
    cases = [np.array([4.,-10.,4.]), np.array([-1.,-2.,-3.]),
             np.array([1.,2.,3.]), np.array([5.,-5.,0.])]
    rng = np.random.default_rng(20261002)
    cases += [rng.normal(-.15, 2., n) for n in [3,5,12,24,48] for _ in range(4)]
    max_error = 0.
    for x in cases:
        n = len(x)
        brute = max(0., max(float(np.sum(x[np.arange(i,i+k)%n]))
                              for i in range(n) for k in range(1,n+1)))
        got = circular_max_interval(x)["deficit_kg"]
        max_error = max(max_error, abs(brute-got))
        assert abs(brute-got) < 1e-7
    wrap = circular_max_interval(cases[0])
    assert wrap["start_index"] == 2 and wrap["hours"] == 2 and wrap["deficit_kg"] == 8.
    return dict(cases=len(cases), maximum_sum_error=max_error,
                explicit_wrap_case=dict(values=[4,-10,4], result=wrap))


def interval_analysis():
    intervals, interval_hours = [], []
    for year in range(2021,2026):
        data = model.load_data(year)
        peak = model.tariff(data["dates"])[1]
        pv = 12.5*data["cf"]
        n = len(pv)
        for utilization in [.55,.675]:
            demand = utilization*10*1000/55
            qmax = np.where(peak, np.minimum(10.,pv),10.)*1000/55
            deficits = demand-qmax
            assert float(sum(deficits)) < 1e-6
            argmax = circular_max_interval(deficits)
            start, hours = argmax["start_index"], argmax["hours"]
            ix = np.arange(start,start+hours) % n
            is_peak = peak[ix]
            start_time = datetime.fromisoformat(str(data["dates"][start]))
            end_time = start_time+timedelta(hours=hours)
            source_end = (datetime(year,1,1)+timedelta(hours=int((start+hours)%n))) if argmax["crosses_year"] else end_time
            source_segments = (f"[{start_time.isoformat(sep=' ')},{year+1}-01-01 00:00:00) + "
                               f"[{year}-01-01 00:00:00,{source_end.isoformat(sep=' ')})") if argmax["crosses_year"] else f"[{start_time.isoformat(sep=' ')},{end_time.isoformat(sep=' ')})"
            peak_demand = demand*int(sum(is_peak))
            peak_production = float(sum(qmax[ix][is_peak]))
            nonpeak_replenishment = float(sum(qmax[ix][~is_peak]-demand))
            direct_deficit = peak_demand-peak_production-nonpeak_replenishment
            bound = model.inventory_bound(pv,peak,demand,10.,55.,0.)
            assert abs(bound-argmax["deficit_kg"]) < 1e-5
            assert abs(direct_deficit-bound) < 1e-5
            row = dict(year=year,utilization=utilization,peak_cap_mw=0.,demand_kgph=demand,
                start_bjt=start_time.isoformat(sep=" "),end_exclusive_bjt=end_time.isoformat(sep=" "),
                source_end_exclusive_bjt=source_end.isoformat(sep=" "),source_segments_bjt=source_segments,
                boundary_interpretation="same_weather_year_cyclic_join" if argmax["crosses_year"] else "within_observed_weather_year",
                interval_hours=hours,crosses_year=argmax["crosses_year"],
                peak_hours=int(sum(is_peak)),nonpeak_hours=int(sum(~is_peak)),
                total_demand_kg=demand*hours,peak_demand_kg=peak_demand,
                peak_production_upper_kg=peak_production,
                nonpeak_production_upper_kg=float(sum(qmax[ix][~is_peak])),
                nonpeak_net_replenishment_kg=nonpeak_replenishment,
                total_production_upper_kg=float(sum(qmax[ix])),
                total_deficit_kg=direct_deficit,inventory_bound_kg=bound,
                bound_difference_kg=direct_deficit-bound,
                storage_demand_hours=bound/demand,
                annual_available_production_surplus_kg=float(sum(qmax)-demand*n))
            intervals.append(row)
            for offset, index in enumerate(ix):
                interval_hours.append(dict(year=year,utilization=utilization,
                    interval_timestamp_bjt=(start_time+timedelta(hours=offset)).isoformat(sep=" "),
                    source_timestamp_bjt=str(data["dates"][index]),
                    pv_available_mw=float(pv[index]),is_peak=int(peak[index]),
                    demand_kg=demand,production_upper_kg=float(qmax[index]),
                    deficit_kg=float(deficits[index])))
    write_csv("binding_intervals.csv",intervals)
    write_csv("binding_interval_hourly.csv",interval_hours)
    return intervals


def read_dispatch(label):
    rows = read_csv(SOURCE/"results"/"dispatch"/f"2025_{label}.csv")
    columns = {k:np.array([float(r[k]) for r in rows]) for k in rows[0] if k != "timestamp_bjt"}
    return np.array([r["timestamp_bjt"] for r in rows]), columns


def chronological_max_interval(values):
    """O(T) ordinary maximum subarray, with no end-to-start connection."""
    x=np.asarray(values,dtype=np.longdouble)
    prefix=np.r_[np.longdouble(0),np.cumsum(x,dtype=np.longdouble)]
    minimum=np.longdouble(0); minimum_at=0
    best=0.; begin=0; length=0
    for end in range(1,len(x)+1):
        value=float(prefix[end]-minimum)
        candidate_length=end-minimum_at
        if value>best+1e-7 or (value>0 and abs(value-best)<=1e-7 and
           (length==0 or (candidate_length,minimum_at)<(length,begin))):
            best,begin,length=value,minimum_at,candidate_length
        if prefix[end]<=minimum:
            minimum,minimum_at=prefix[end],end
    return dict(start_index=int(begin),hours=int(length),
                deficit_kg=float(np.sum(x[begin:begin+length],dtype=np.longdouble)))


def chronological_analysis():
    """Boundary diagnostic only: real ordering, freely supplied initial inventory,
    no requirement to restore terminal inventory, no cyclic closure and no LP.
    """
    # Verify the new noncyclic routine separately, including a sequence for which
    # circular joining changes the result from four to eight.
    samples=[np.array([4.,-10.,4.]),np.array([-1.,-2.]),np.array([1.,2.])]
    rng=np.random.default_rng(20261003)
    samples += [rng.normal(-.1,2.,n) for n in [3,12,24,48] for _ in range(3)]
    maximum_error=0.
    for x in samples:
        brute=max(0.,max(float(np.sum(x[i:j])) for i in range(len(x)) for j in range(i+1,len(x)+1)))
        got=chronological_max_interval(x)["deficit_kg"]
        maximum_error=max(maximum_error,abs(brute-got))
        assert abs(got-brute)<1e-7
    years=[model.load_data(year) for year in range(2021,2026)]
    dates=np.concatenate([d["dates"] for d in years])
    cf=np.concatenate([d["cf"] for d in years])
    chronology=dates.astype("datetime64[h]")
    assert len(dates)==43824 and np.all(np.diff(chronology)==np.timedelta64(1,"h"))
    peak=model.tariff(dates)[1]
    demand=.675*10*1000/55
    pv=12.5*cf
    qmax=np.where(peak,np.minimum(10.,pv),10.)*1000/55
    windows=[("full_2021_2025","2021-01-01 00:00:00","2026-01-01 00:00:00")]
    windows += [(f"winter_{year}_{year+1}",f"{year}-11-01 00:00:00",f"{year+1}-03-01 00:00:00") for year in range(2021,2025)]
    rows=[]
    for label,window_start,window_end in windows:
        selected=np.flatnonzero((dates>=window_start)&(dates<window_end))
        assert np.all(np.diff(selected)==1)
        found=chronological_max_interval(demand-qmax[selected])
        local_start=found["start_index"]; hours=found["hours"]
        ix=selected[local_start:local_start+hours]
        first=datetime.fromisoformat(str(dates[ix[0]]))
        end=first+timedelta(hours=hours)
        peak_hours=int(sum(peak[ix])); nonpeak_hours=hours-peak_hours
        peak_production=float(np.sum(qmax[ix][peak[ix]],dtype=np.longdouble))
        nonpeak_net=float(np.sum(qmax[ix][~peak[ix]]-demand,dtype=np.longdouble))
        components_deficit=demand*peak_hours-peak_production-nonpeak_net
        assert abs(components_deficit-found["deficit_kg"])<1e-5
        rows.append(dict(window=label,window_start_bjt=window_start,window_end_exclusive_bjt=window_end,
            window_hours=len(selected),utilization=.675,peak_cap_mw=0.,demand_kgph=demand,
            start_bjt=first.isoformat(sep=" "),end_exclusive_bjt=end.isoformat(sep=" "),
            touches_window_start=bool(first.isoformat(sep=" ")==window_start),
            touches_window_end=bool(end.isoformat(sep=" ")==window_end),
            interval_hours=hours,peak_hours=peak_hours,nonpeak_hours=nonpeak_hours,
            total_demand_kg=demand*hours,peak_demand_kg=demand*peak_hours,
            peak_production_upper_kg=peak_production,
            nonpeak_production_upper_kg=float(np.sum(qmax[ix][~peak[ix]],dtype=np.longdouble)),
            nonpeak_net_replenishment_kg=nonpeak_net,
            total_production_upper_kg=float(np.sum(qmax[ix],dtype=np.longdouble)),
            total_deficit_kg=components_deficit,storage_demand_hours=components_deficit/demand,
            reconstruction_difference_kg=components_deficit-found["deficit_kg"],
            boundary_interpretation="actual_chronological_noncyclic_free_initial_no_terminal_restoration"))
    write_csv("chronological_binding.csv",rows)
    summary_path=OUT/"analysis_v2_summary.json"
    report=json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}
    cyclic_2025=next(r["total_deficit_kg"] for r in report.get("binding_intervals",[]) if r["year"]==2025 and r["utilization"]==.675)
    diagnostic=dict(status="passed",created_at_utc=datetime.now(timezone.utc).isoformat(),
        purpose="Sensitivity diagnostic for annual cyclic joins; not a replacement result for the design's cyclic steady-state model.",
        boundary="Actual contiguous 2021-2025 weather chronology; free initial inventory within storage capacity; no terminal restoration; no cyclic joins; no optimization solves.",
        winter_window_definition="November 1 00:00 through March 1 00:00, end excluded; includes leap day when present.",
        endpoint_note="The five-year maximum reaches the data endpoint on 2026-01-01; the 2025/26 winter is incomplete. Its 873.44 kg value is a finite-sample diagnostic, not an observed full-winter requirement or a substitute for the 2025 cyclic design value.",
        algorithm_verification=dict(cases=len(samples),maximum_error=maximum_error,
            noncyclic_wrap_counterexample=dict(values=[4,-10,4],ordinary_maximum=4,circular_maximum=8)),
        rows=rows,comparison_with_2025_cyclic=dict(cyclic_2025_deficit_kg=cyclic_2025,
            actual_five_year_maximum_deficit_kg=rows[0]["total_deficit_kg"],
            chronological_minus_2025_cyclic_kg=rows[0]["total_deficit_kg"]-cyclic_2025),
        total_hours=43824)
    report["chronological_boundary_diagnostic"]=diagnostic
    report.setdefault("input_sha256",{}).update({str(path.relative_to(SOURCE)):hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(INPUTS)})
    summary_path.write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(diagnostic,ensure_ascii=True,indent=2))
    return diagnostic


def labels_from_dates(dates):
    _,_,multipliers = model.tariff(dates)
    names = {1.:"平",.25:"谷",1.75:"峰",.1:"深谷",2.:"尖峰"}
    labels = np.array([names[float(v)] for v in multipliers])
    return labels


def savings_analysis():
    dates,b0 = read_dispatch("B0")
    d1,b1 = read_dispatch("B1_H500")
    assert np.array_equal(dates,d1)
    assert np.allclose(b0["price_yuanmwh"],b1["price_yuanmwh"])
    c = b0["price_yuanmwh"]
    p0,p1 = b0["electrolyser_mw"],b1["electrolyser_mw"]
    u0,u1 = b0["pv_used_mw"],b1["pv_used_mw"]
    g0,g1 = b0["grid_mw"],b1["grid_mw"]
    cpv,c_ref = 100.,350.
    cost0 = float(sum(c*g0+cpv*u0))
    cost1 = float(sum(c*g1+cpv*u1))
    actual_savings = cost0-cost1
    timing = c*(p0-p1)
    pv_substitution = (c-cpv)*(u1-u0)
    pv_reference_value = (c_ref-cpv)*(u1-u0)
    import_structure = (c-c_ref)*(g0-g1)
    categories = labels_from_dates(dates)
    category_rows = []
    for label in ["平","谷","峰","深谷","尖峰"]:
        ix = categories == label
        category_rows.append(dict(tariff_category=label,hours=int(sum(ix)),
            production_shift_contribution_yuan=float(sum(timing[ix])),
            pv_substitution_contribution_yuan=float(sum(pv_substitution[ix])),
            pv_increment_value_flat_reference_yuan=float(sum(pv_reference_value[ix])),
            grid_timing_structure_gain_yuan=float(sum(import_structure[ix])),
            pv_increment_mwh=float(sum((u1-u0)[ix])),
            net_grid_reduction_mwh=float(sum((g0-g1)[ix])),
            direct_cost_savings_yuan=float(sum((c*(g0-g1)+cpv*(u0-u1))[ix]))))
    write_csv("savings_decomposition_by_tariff.csv",category_rows)
    decompositions = [
        dict(decomposition="production_and_pv",component="生产时移贡献",value_yuan=float(sum(timing)),
             formula="sum_t c_t*(p_B0-p_B1)*dt"),
        dict(decomposition="production_and_pv",component="光伏替代贡献（含时序重排）",value_yuan=float(sum(pv_substitution)),
             formula="sum_t (c_t-c_pv)*(u_B1-u_B0)*dt"),
        dict(decomposition="flat_reference",component="现场光伏增量价值（平段价基准）",value_yuan=float(sum(pv_reference_value)),
             formula="(c_ref-c_pv)*sum_t(u_B1-u_B0)*dt"),
        dict(decomposition="flat_reference",component="购电时段结构变化收益",value_yuan=float(sum(import_structure)),
             formula="sum_t(c_t-c_ref)*(g_B0-g_B1)*dt"),
    ]
    for row in decompositions:
        row["share_of_actual_savings_percent"] = row["value_yuan"]/actual_savings*100
        row["reference_price_yuanmwh"] = c_ref if row["decomposition"] == "flat_reference" else ""
        row["pv_opportunity_price_yuanmwh"] = cpv
    write_csv("savings_decomposition.csv",decompositions)
    error_original = actual_savings-float(sum(timing)+sum(pv_substitution))
    error_reference = actual_savings-float(sum(pv_reference_value)+sum(import_structure))
    assert abs(error_original)<1e-4 and abs(error_reference)<1e-4
    assert abs(float(sum(p0)-sum(p1)))<1e-7
    return dict(actual_dispatch_cost_B0_yuan=cost0,actual_dispatch_cost_B1_H500_yuan=cost1,
        savings_yuan=actual_savings,savings_percent=actual_savings/cost0*100,
        extra_pv_used_mwh=float(sum(u1)-sum(u0)),unchanged_production_mwh=float(sum(p0)),
        production_energy_difference_mwh=float(sum(p0)-sum(p1)),
        components=decompositions,original_identity_error_yuan=error_original,
        flat_reference_identity_error_yuan=error_reference,
        interpretation="Exact accounting identities for saved dispatches; alternative allocations of the same total saving, not unique or independent causal contributions. The flat-reference identity uses equal total electricity consumption.")


def peak_service_analysis():
    dates,b1 = read_dispatch("B1_H200")
    d2,b2 = read_dispatch("B2_H200_G3p3")
    assert np.array_equal(dates,d2)
    categories = labels_from_dates(dates)
    prices = b1["price_yuanmwh"]
    assert np.allclose(prices,b2["price_yuanmwh"])
    rows = []
    for label in ["平","谷","峰","深谷","尖峰"]:
        ix = categories == label
        row = dict(tariff_category=label,hours=int(sum(ix)),price_yuanmwh=float(prices[ix][0]))
        for name,b in [("B1",b1),("B2",b2)]:
            row[f"{name}_grid_mwh"] = float(sum(b["grid_mw"][ix]))
            row[f"{name}_pv_mwh"] = float(sum(b["pv_used_mw"][ix]))
            row[f"{name}_production_mwh"] = float(sum(b["electrolyser_mw"][ix]))
            row[f"{name}_grid_cost_yuan"] = float(sum((prices*b["grid_mw"])[ix]))
            row[f"{name}_pv_opportunity_cost_yuan"] = 100.*row[f"{name}_pv_mwh"]
            row[f"{name}_cost_yuan"] = row[f"{name}_grid_cost_yuan"]+row[f"{name}_pv_opportunity_cost_yuan"]
        for metric in ["grid_mwh","pv_mwh","production_mwh","grid_cost_yuan","pv_opportunity_cost_yuan","cost_yuan"]:
            row[f"B2_minus_B1_{metric}"] = row[f"B2_{metric}"]-row[f"B1_{metric}"]
        rows.append(row)
    write_csv("h200_service_cost_by_tariff.csv",rows)
    annual = read_csv(SOURCE/"results"/"annual_comparison.csv")
    matched = {r["label"]:r for r in annual if r["year"] == "2025"}
    b1_primary = float(matched["B1_H200"]["primary_optimal_cost_yuan"])
    b1_saved_cost = sum(r["B1_cost_yuan"] for r in rows)
    b2_saved_cost = sum(r["B2_cost_yuan"] for r in rows)
    saved_delta = b2_saved_cost-b1_saved_cost
    secondary_allowance = b1_saved_cost-b1_primary
    primary_delta = b2_saved_cost-b1_primary
    assert abs(saved_delta-sum(r["B2_minus_B1_cost_yuan"] for r in rows))<1e-5
    assert abs(primary_delta-(saved_delta+secondary_allowance))<1e-5
    return dict(storage_kg=200.,B2_peak_cap_mw=3.3,
        B1_primary_optimal_cost_yuan=b1_primary,B1_saved_secondary_cost_yuan=b1_saved_cost,
        B2_saved_cost_yuan=b2_saved_cost,saved_dispatch_cost_difference_yuan=saved_delta,
        B1_secondary_tolerance_bridge_yuan=secondary_allowance,
        service_increment_against_primary_yuan=primary_delta,
        tariff_category_differences=[{k:v for k,v in r.items() if k.startswith("B2_minus") or k in ["tariff_category","hours","price_yuanmwh"]} for r in rows],
        peak_energy_difference_mwh=sum(r["B2_minus_B1_grid_mwh"] for r in rows if r["tariff_category"] in ["峰","尖峰"]),
        interpretation="Differences are B2 minus the saved lexicographic B1 dispatch. Add the explicitly reported approximately CNY 0.01 secondary-cost allowance to reconcile with incremental service cost measured against primary optimal B1 cost.")


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    algorithm = check_interval_algorithm()
    intervals = interval_analysis()
    savings = savings_analysis()
    service = peak_service_analysis()
    report = dict(status="passed",created_at_utc=datetime.now(timezone.utc).isoformat(),
        source_directory=".",analysis_directory=".",new_optimization_solves=0,
        interval_convention="Beijing time (UTC+08:00), half-open [start,end). Crossing-year intervals repeat the same year's cyclic profile and use extended calendar labels.",
        argmax_tie_rule="Shortest interval, then earliest start among sums equal within 1e-7 kg.",
        annual_boundary_note="Every u=0.675 binding interval crosses the within-year cyclic join; extended next-year calendar dates do not imply actual weather from the following year. Consult source_segments_bjt and source_timestamp_bjt for the actual input records.",
        maximum_binding_bound_difference_kg=max(abs(r["bound_difference_kg"]) for r in intervals),
        interval_algorithm_verification=algorithm,binding_intervals=intervals,
        savings_decomposition=savings,h200_service_cost_by_tariff=service,
        input_sha256={str(path.relative_to(SOURCE)):hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(INPUTS)})
    (OUT/"analysis_v2_summary.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(dict(status="passed",binding_intervals=len(intervals),
        savings_yuan=savings["savings_yuan"],savings_components=savings["components"],
        service_increment_against_primary_yuan=service["service_increment_against_primary_yuan"],
        service_tariff_differences=service["tariff_category_differences"]),ensure_ascii=True,indent=2))


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--chronological-only",action="store_true")
    args=parser.parse_args()
    if args.chronological_only:
        chronological_analysis()
    else:
        main()
        chronological_analysis()
