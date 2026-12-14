"""Independent small-system verification. Synthetic fixtures are tests, not study data.

Uses direct CSV arithmetic and exhaustive circular-window enumeration rather
than the model's residual and inventory-bound implementations for checks.
"""
from pathlib import Path
import csv
import hashlib
import json
import sys
from datetime import datetime, timedelta, timezone

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / ".deps"))
import numpy as np
import model

OUT = ROOT / "results"
CASES = OUT / "independent_test_dispatch"


def fixture(n=24, start="2024-09-01 00:00:00", cf=None):
    start = datetime.fromisoformat(start)
    dates = np.array([(start + timedelta(hours=i)).strftime("%Y-%m-%d %H:%M:%S") for i in range(n)])
    return dict(year="synthetic_test_only", dates=dates,
                cf=np.zeros(n) if cf is None else np.asarray(cf))


def independent_peak(dates):
    h = np.array([datetime.fromisoformat(str(d)).hour for d in dates])
    return ((8 <= h) & (h < 11)) | ((19 <= h) & (h < 24))


def exhaustive_bound(pv, peak, demand, power, sec, cap):
    qmax = np.array([min(power, p + cap) if k else power for p, k in zip(pv, peak)]) * 1000. / sec
    deficits = demand - qmax
    if sum(deficits) > 1e-6:
        return float("inf")
    return max(0., max(float(sum(np.take(deficits, range(i, i + length), mode="wrap")))
                         for i in range(len(pv)) for length in range(1, len(pv) + 1)))


def audit_csv(path, cfg, initial=None, final=None, peak_cap=None):
    with path.open(encoding="utf-8-sig") as f:
        records = list(csv.DictReader(f))
    a = {k: np.array([float(r[k]) for r in records]) for k in records[0] if k != "timestamp_bjt"}
    dates = [r["timestamp_bjt"] for r in records]
    p, pv, g, s = (a[k] for k in ["electrolyser_mw", "pv_used_mw", "grid_mw", "storage_end_kg"])
    previous = np.r_[s[-1] if initial is None else initial, s[:-1]]
    produced = p * 1000 / cfg["sec_kwhkg"]
    delivered = a["hydrogen_delivered_kg"]
    losses = cfg["loss_per_hour"] * previous
    balance = previous + produced - delivered - losses - s
    # Total conservation must include the declared initial/final inventory.
    start_inventory = float(s[-1] if initial is None else initial)
    expected_production = sum(delivered) + sum(losses) + s[-1] - start_inventory
    peak = independent_peak(dates)
    checks = {
        "hydrogen_residual_max_kg": float(max(abs(balance))),
        "total_hydrogen_residual_kg": float(abs(sum(produced) - expected_production)),
        "electricity_residual_max_mw": float(max(abs(pv + g - p))),
        "inventory_lower_violation_kg": float(max(0, -min(s))),
        "inventory_upper_violation_kg": float(max(0, max(s) - cfg["storage_kg"])),
        "grid_lower_violation_mw": float(max(0, -min(g))),
        "power_upper_violation_mw": float(max(0, max(p) - cfg["power_mw"])),
        "pv_availability_violation_mw": float(max(0, max(pv - a["pv_mw"]))),
        "demand_delivery_residual_kg": float(max(abs(delivered - cfg["demand_kgph"]))),
        "peak_cap_violation_mw": float(max(0, max(g[peak]) - peak_cap)) if peak_cap is not None else 0.,
        "peak_label_mismatches": int(sum(peak != a["is_peak"].astype(bool))),
        "final_inventory_residual_kg": float(abs(s[-1] - final)) if final is not None else 0.,
    }
    if cfg["ramp_fraction"] is not None:
        diffs = np.diff(np.r_[p[-1], p]) if initial is None else np.diff(p)
        checks["ramp_violation_mw"] = float(max(0, max(abs(diffs)) - cfg["ramp_fraction"] * cfg["power_mw"]))
    tol = 1e-4
    return dict(checks=checks, passed=all(v <= tol for v in checks.values()),
                produced_hydrogen_kg=float(sum(produced)), delivered_hydrogen_kg=float(sum(delivered)),
                storage_losses_kg=float(sum(losses)), initial_inventory_kg=start_inventory,
                final_inventory_kg=float(s[-1]), peak_grid_max_mw=float(max(g[peak])),
                dispatch_file=str(path.relative_to(ROOT)))


def safe_value(value):
    return value if np.isfinite(value) else "infinity"


def main():
    CASES.mkdir(parents=True, exist_ok=True)
    test_results, failures, findings = [], [], []
    def record(name, test_passed, **details):
        details.pop("passed",None)
        test_results.append(dict(name=name, passed=bool(test_passed), **details))
        if not test_passed:
            failures.append(name)
        print(f"{'PASS' if test_passed else 'FAIL'} {name}", flush=True)

    black = fixture()
    cfg = model.DEFAULT | dict(pv_mw=12.5, power_mw=10., demand_kgph=100., sec_kwhkg=55., storage_kg=500.)
    b = model.inventory_bound(np.zeros(24), independent_peak(black["dates"]), demand=100., power=10., sec=55., cap=0.)
    m = model.solve(black, cfg, peak_cap=0., objective="min_storage")
    record("24h_black_minimum_inventory_500kg", m["success"] and abs(b-500)<1e-5 and abs(m.get("minimum_storage_kg", -1)-500)<1e-5,
           analytical_bound_kg=b, lp_minimum_storage_kg=m.get("minimum_storage_kg"), lp_status=m["status"])
    low = model.solve(black, cfg | dict(storage_kg=499.9), peak_cap=0.)
    record("24h_black_499p9kg_infeasible", not low["success"] and low["status"] == 2, lp_status=low["status"])
    save = str((CASES / "black_cyclic_500kg.csv").relative_to(ROOT))
    full = model.solve(black, cfg, peak_cap=0., save=save)
    aud = audit_csv(ROOT / save, cfg, peak_cap=0.) if full["success"] else {}
    record("24h_black_500kg_feasible_conservation", full["success"] and aud.get("passed", False), **aud)

    # At a horizon beginning in a peak hour, cyclic inventory must be restored;
    # a zero-inventory cold start must instead be infeasible under a zero grid cap.
    shifted = fixture(start="2024-09-01 19:00:00")
    save = str((CASES / "black_shifted_cyclic.csv").relative_to(ROOT))
    shifted_result = model.solve(shifted, cfg, peak_cap=0., save=save)
    aud = audit_csv(ROOT / save, cfg, peak_cap=0.) if shifted_result["success"] else {}
    record("shifted_cyclic_inventory_restored_no_free_hydrogen", shifted_result["success"] and aud.get("passed",False)
           and abs(aud.get("produced_hydrogen_kg", 0)-2400)<1e-5, **aud)
    cold = model.solve(shifted, cfg, peak_cap=0., initial_kg=0., final_kg=0.)
    record("shifted_zero_initial_inventory_cold_start_infeasible", not cold["success"] and cold["status"]==2,
           lp_status=cold["status"])
    save = str((CASES / "black_fixed_initial_final.csv").relative_to(ROOT))
    restored = model.solve(shifted, cfg, peak_cap=0., initial_kg=500., final_kg=500., save=save)
    aud = audit_csv(ROOT/save, cfg, initial=500., final=500., peak_cap=0.) if restored["success"] else {}
    record("fixed_500kg_initial_final_conservation", restored["success"] and aud.get("passed",False), **aud)

    # Random 24/48-hour cases include capacity shortage, zero and positive storage,
    # nonzero peak caps and year-boundary or seasonal tariff dates.
    rng = np.random.default_rng(20261001)
    random_details = []
    for i in range(48):
        n = 24 if i % 2 == 0 else 48
        data = fixture(n=n, start=["2024-01-01 00:00:00", "2024-07-01 00:00:00", "2024-12-31 11:00:00"][i%3],
                       cf=rng.uniform(0., 1., n))
        c = model.DEFAULT | dict(power_mw=float(rng.choice([4.,5.5,7.,10.,14.])),
             pv_mw=float(rng.choice([0.,2.,8.,12.5,20.])), demand_kgph=float(rng.choice([60.,100.,130.,160.])),
             sec_kwhkg=float(rng.choice([50.,55.,60.])), storage_kg=5000.)
        cap = float(rng.choice([0.,1.,3.]))
        pv = c["pv_mw"] * data["cf"]
        peak = independent_peak(data["dates"])
        direct = exhaustive_bound(pv,peak,c["demand_kgph"],c["power_mw"],c["sec_kwhkg"],cap)
        fast = model.inventory_bound(pv,peak,c["demand_kgph"],c["power_mw"],c["sec_kwhkg"],cap)
        result = model.solve(data,c,peak_cap=cap,objective="min_storage")
        fast_agrees = abs(direct-fast)<1e-5 if np.isfinite(direct) else np.isinf(fast)
        lp_agrees = result["success"] and abs(result["minimum_storage_kg"]-direct)<1e-4 if np.isfinite(direct) else not result["success"] and result["status"]==2
        detail = dict(case=i,n=n,cap_mw=cap,power_mw=c["power_mw"],pv_mw=c["pv_mw"],demand_kgph=c["demand_kgph"],
              sec_kwhkg=c["sec_kwhkg"],exhaustive_bound_kg=safe_value(direct),fast_bound_kg=safe_value(fast),
              lp_minimum_kg=result.get("minimum_storage_kg"),lp_status=result["status"],
              bound_agrees=bool(fast_agrees),lp_agrees=bool(lp_agrees))
        if np.isfinite(direct):
            at = model.solve(data,c|dict(storage_kg=direct),peak_cap=cap)
            detail["at_bound_feasible"] = bool(at["success"])
            lp_agrees = lp_agrees and at["success"]
            if direct>0.2:
                below = model.solve(data,c|dict(storage_kg=direct-0.1),peak_cap=cap)
                detail["below_bound_infeasible"] = bool(not below["success"] and below["status"]==2)
                lp_agrees = lp_agrees and detail["below_bound_infeasible"]
        detail["passed"]=bool(fast_agrees and lp_agrees)
        random_details.append(detail)
    record("48_random_circular_bound_vs_exhaustive_and_lp", all(x["passed"] for x in random_details),
           random_seed=20261001,cases=random_details)

    # Independent CSV balance checks also cover inventory leakage, ramping,
    # and nonzero peak imports, which lie outside the analytical-bound theorem.
    physical = fixture(n=48,start="2024-07-01 00:00:00",cf=np.maximum(0,np.sin((np.arange(48)%24-8)*np.pi/14)))
    rich = model.DEFAULT | dict(storage_kg=1000.,loss_per_hour=.001,ramp_fraction=.3)
    save = str((CASES / "loss_ramp_cap.csv").relative_to(ROOT))
    rich_res=model.solve(physical,rich,peak_cap=2.,save=save)
    aud=audit_csv(ROOT/save,rich,peak_cap=2.) if rich_res["success"] else {}
    record("48h_loss_ramp_nonzero_peak_cap_balances",rich_res["success"] and aud.get("passed",False),**aud)

    # A constant-production benchmark must retain the electrolyser nameplate bound.
    small=model.DEFAULT|dict(power_mw=4.,pv_mw=0.,storage_kg=0.)
    over=model.solve(black,small,constant=True)
    pass_power=not over["success"] or over.get("power_max_mw",0)<=small["power_mw"]+1e-5
    record("constant_mode_retains_nameplate_limit",pass_power,lp_status=over["status"],
           reported_power_max_mw=over.get("power_max_mw"),nameplate_mw=small["power_mw"])
    if not pass_power:
        findings.append(dict(severity="medium", issue="constant=True overrides electrolyser nameplate bounds",
         example="power_mw=4, demand=100 kg/h, SEC=55 kWh/kg returns feasible at 5.5 MW",
         impact="Default 10 MW cases unaffected, but undersized constant-production cases are invalid",
         fix="Reject demand power greater than nameplate in constant mode, or retain both constraints"))

    # Lexicographic cost then maximum-peak-import minimization. Uniform September
    # peak prices give closed forms; January sharp-peak prices create a deliberate
    # conflict, proving the second stage must preserve the first objective.
    lex_cases=[]
    for storage,month,expected in [(0.,9,5.5),(100.,9,4.4),(200.,9,3.3),(500.,9,0.),(200.,1,5.5-0.01/187.5)]:
        data=fixture(start=f"2024-{month:02d}-01 00:00:00")
        c=model.DEFAULT|dict(storage_kg=storage,pv_mw=0.)
        primary=model.solve(data,c)
        limit=primary["cost_yuan"]+0.01
        save=str((CASES/f"lex_month{month}_h{int(storage)}.csv").relative_to(ROOT))
        secondary=model.solve(data,c,objective="min_peak",cost_limit=limit,save=save)
        aud=audit_csv(ROOT/save,c) if secondary["success"] else {}
        passed=(secondary["success"] and aud.get("passed",False)
            and abs(secondary["minimum_peak_grid_mw"]-expected)<1e-5
            and abs(secondary["minimum_peak_grid_mw"]-secondary["peak_grid_max_mw"])<1e-6
            and secondary["cost_yuan"]<=limit+1e-5
            and secondary["cost_yuan"]>=primary["cost_yuan"]-1e-5)
        lex_cases.append(dict(storage_kg=storage,month=month,passed=bool(passed),
            primary_cost_yuan=primary["cost_yuan"],secondary_cost_yuan=secondary.get("cost_yuan"),
            expected_peak_max_mw=expected,secondary_peak_max_mw=secondary.get("minimum_peak_grid_mw"),
            secondary_audit=aud))
    record("lexicographic_secondary_objective_five_hand_solutions",all(x["passed"] for x in lex_cases),cases=lex_cases)
    lex_random=[]
    for i in range(12):
        data=fixture(n=48,cf=rng.uniform(0.,1.,48),start="2024-01-01 00:00:00" if i%2 else "2024-07-01 00:00:00")
        c=model.DEFAULT|dict(storage_kg=float(rng.choice([100.,200.,400.])),pv_mw=float(rng.choice([2.,8.,12.5])))
        primary=model.solve(data,c)
        limit=primary["cost_yuan"]+0.01
        secondary=model.solve(data,c,objective="min_peak",cost_limit=limit)
        passed=secondary["success"] and primary["cost_yuan"]-1e-5<=secondary["cost_yuan"]<=limit+1e-5
        detail=dict(case=i,primary_cost_yuan=primary["cost_yuan"],cost_limit_yuan=limit,
                    secondary_cost_yuan=secondary.get("cost_yuan"),minimum_peak_grid_mw=secondary.get("minimum_peak_grid_mw"))
        if secondary["success"] and secondary["minimum_peak_grid_mw"]>0.001:
            # A stricter peak cap combined with the same cost limit must be infeasible.
            tighter=model.solve(data,c,peak_cap=secondary["minimum_peak_grid_mw"]-0.001,cost_limit=limit)
            detail["strictly_lower_peak_infeasible"]=not tighter["success"] and tighter["status"]==2
            passed=passed and detail["strictly_lower_peak_infeasible"]
        detail["passed"]=bool(passed)
        lex_random.append(detail)
    record("lexicographic_12_random_cost_preservation_and_peak_optimality",all(x["passed"] for x in lex_random),cases=lex_random)

    checklist = [
      "Identify the device as a continuously dispatchable aggregate electrolyser; minimum stable load and start/stop are absent.",
      "Use the circular inventory theorem only for lossless storage, unrestricted production ramp, divisible production, fixed hourly demand, and unrestricted off-peak grid supply.",
      "Treat the cyclic solution as repeatable steady operation; cold-start operation requires declared initial inventory and terminal restoration.",
      "State that PV is derived from reanalysis irradiance and a simplified temperature correction, rather than measured plant output or a calibrated PVWatts model.",
      "Peak_cap constrains grid import at the production site during policy-defined peak hours; this alone does not estimate the Xinjiang system load peak or avoided curtailment.",
      "PV opportunity cost assumes every unused PV MWh can be exported at its stated opportunity value, with no export capacity or export-revenue changes.",
      "The objective covers electricity sourcing only; it is not full hydrogen levelized cost and excludes electrolyser/storage capital and maintenance unless added separately.",
      "The operation is grid-connected mixed-electricity hydrogen; do not equate the PV share with certification or claim all output is green hydrogen.",
      "Retain boundary-day handling and Beijing-time peak labels when moving from radiation endpoints to dispatch intervals.",
      "The dispatch LP has full-period information and serves as a planning benchmark; forecast-based rolling tests require separate results.",
      "For an economic benchmark with nonunique hourly solutions, report the minimum possible peak import within the stated first-stage cost tolerance; do not attribute arbitrary solver tie-breaking to economic necessity.",
    ]
    report=dict(status="passed" if not failures else "issues_found", checked_at_utc=datetime.now(timezone.utc).isoformat(),
        model_sha256=hashlib.sha256((ROOT/"model.py").read_bytes()).hexdigest(),
        tested_file="model.py",test_fixture_note="All fixtures in this file are explicitly synthetic verification data, never empirical inputs for paper findings.",
        total_test_groups=len(test_results),passed_groups=sum(x["passed"] for x in test_results),failures=failures,
        results=test_results,findings=findings,substantive_review_checklist=checklist)
    (OUT/"independent_validation.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps({k:report[k] for k in ["status","total_test_groups","passed_groups","failures","findings"]},ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
