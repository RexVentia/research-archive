"""Run all independent checks, optimum searches, and optional paper figures.

    python study.py --out results --figures
"""
import argparse
import csv
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from exact_table import RationalTable, rational_checks
from independent_audit import quartic_check, tolerance_checks
from geometry_audit import geometry_checks
from robust_lengths import audit as general_length_checks
from rectifier import (C, by_length, cu_si, copper_k, finite_volume, global_optimum,
                       increasing_pair, plateau_height, plateau_heights, profile_pair)


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def tabulate_approximation(pair, n):
    edges = np.linspace(pair.cold, pair.hot, n+1)
    quantities = []
    for primitive in (pair.int_a, pair.int_b):
        averages = np.diff(primitive(edges)) / np.diff(edges)
        # Uniform temperature bins. Common width and common 10^6 cancel.
        quantities.append([int(np.rint(x * 10**6)) for x in averages])
    table = RationalTable(*quantities)
    r, value = table.optimum()
    return {"bins": n, "r":float(r), "value":float(value),
            "value_exact":str(value),"r_exact":str(r), "distinct_events":len(table.events())}


def model_runs():
    models, rows = {}, []
    for name in ["sine","cubic","tanh","square","flat","optimal_flat"]:
        pair = profile_pair(name)
        rows.append({"profile":name, **{key: by_length(pair,r).ratio
                    for r,key in [(1,"R_match"), (2.7,"R_2_7"), (3,"R_3"), (3.3,"R_3_3")]}})
        models[name] = pair
    assert abs(rows[0]["R_3"] - 1.5) < 1e-12
    assert abs(rows[1]["R_3"] - 37/23) < 1e-12
    assert abs(rows[3]["R_3"] - (1+C)/(1-C)) < 1e-12
    h = plateau_height(2.7,3.3)
    plateau_r = (1+4*h)/(1-4*h)
    assert max(abs(by_length(models["flat"],r).ratio-plateau_r)
               for r in np.linspace(2.7,3.3,41)) < 1e-12
    low, high = plateau_heights(2.7, 3.3)
    guaranteed = (1 + 4*low) / (1 - 4*high)
    assert max(abs(by_length(models["optimal_flat"],r).ratio - guaranteed)
               for r in np.linspace(2.7,3.3,101)) < 1e-12
    assert abs(guaranteed - by_length(models["square"],2.7).ratio) < 1e-12
    return models, rows


def copper_runs():
    models, rows = {}, []
    for method in ["pchip","linear"]:
        pair = cu_si(method)
        models[method] = pair
        best, hi, splits, evals = global_optimum(pair)
        r = pair.r0*best.s/(1-best.s)
        balanced = by_length(pair,pair.r0)
        # Largest contiguous interval around this optimum containing 95% of
        # the rectification excess R-1, with explicit, tested brackets.
        cut = 1+0.95*(best.ratio-1)
        gap = lambda x: by_length(pair,x).ratio-cut
        lower = brentq(gap, pair.r0, r)
        upper = brentq(gap,r,20)
        rows.append({"interpolation":method,"r0":pair.r0,"matched_R":balanced.ratio,
                     "r_feasible":r,"p_K":best.p,"q_K":best.q,"feasible_R":best.ratio,
                     "upper_R":hi,"R_at_5":by_length(pair,5.).ratio,
                     "splits":splits,"evaluations":evals,
                     "left_95pct_crossing":lower,"right_95pct_crossing":upper,
                     "delta_fixed_geometries":(np.sqrt(best.ratio/balanced.ratio)-1) /
                                              (np.sqrt(best.ratio/balanced.ratio)+1)})
    return models, rows


def spatial_checks(syn, real, physical_best):
    rows = []
    for name, pair, r in [
        ("sine_match",syn["sine"],1.),("sine_peak",syn["sine"],3.),
        ("increasing",increasing_pair(),3.),
        ("cu_match",real,real.r0),("cu_ratio5",real,5.),("cu_peak",real,physical_best),
        ("cubic_peak",syn["cubic"],3.), ("smooth8_peak",syn["tanh"],3.)
    ]:
        ref = by_length(pair,r)
        for cells in (64,256,1024,4096):
            jf,p = finite_volume(pair,r,cells)
            jr,q = finite_volume(pair,r,cells,forward=False)
            rows.append({"case":name,"r":r,"cells_per_layer":cells,"FV_R":jf/jr,
                         "integral_R":ref.ratio,"abs_ratio_error":abs(jf/jr-ref.ratio),
                         "abs_p_error":abs(p-ref.p),"abs_q_error":abs(q-ref.q)})
    for row in rows:
        if row["cells_per_layer"]==4096:
            assert row["abs_ratio_error"] < 2e-5
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("results"))
    parser.add_argument("--figures",action="store_true")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    syn, shapes = model_runs()
    real, cu = copper_runs()
    tables=[tabulate_approximation(real["pchip"],n) for n in [32,64,128,256]]
    spatial=spatial_checks(syn,real["pchip"],cu[0]["r_feasible"])
    checks=rational_checks()
    # Independently integrate the original Cu fit by adaptive quadrature.
    err=[]
    for t in np.linspace(16,275,29):
        reference=quad(copper_k,15,t,epsabs=1e-8,epsrel=2e-12)[0]
        err.append(abs(reference-real["pchip"].int_a(t))/reference)
    checks["max_quad_relative_difference"]=max(err)
    assert max(err)<1e-10
    inc=increasing_pair()
    checks["polynomial_R_at_3"]=by_length(inc,3).ratio
    checks["tolerance_height"]=plateau_height(2.7,3.3)
    checks["separate_plateau_heights"] = list(plateau_heights(2.7, 3.3))
    # Equation (14) also covers intervals lying entirely to either side of 3.
    windows = ((1.2, 1.7), (2., 2.5), (3.5, 6.), (8., 15.), (2., 2.), (4., 4.))
    for lower, upper in windows:
        plateau = profile_pair("optimal_flat", r_min=lower, r_max=upper)
        guarantee = min(by_length(syn["square"], r).ratio for r in (lower, upper))
        for r in np.linspace(lower, upper, 17):
            assert abs(by_length(plateau, r).ratio - guarantee) < 2e-12
    checks["off_peak_plateau_windows"] = [list(window) for window in windows]
    checks["quartic_positive_match"] = quartic_check()
    checks["geometry_audit"] = geometry_checks()
    checks["independent_amplitude_design"], general_rows, nodes = general_length_checks()
    node_rows = [dict(theta=t, cumulative_a=a, cumulative_b=b) for t,a,b in nodes]
    # Convert independent +/-10% layer errors to the extreme ratios before
    # evaluating a second implementation of the c = pi/10 plateau.
    endpoints = (27/11, 11/3)
    cap = profile_pair("optimal_flat", r_min=endpoints[0], r_max=endpoints[1])
    value = (1+C)*(1-3*C/19)/((1-C)*(1+3*C/19))
    for r in [endpoints[0], 3., endpoints[1]]:
        assert abs(by_length(cap,r).ratio-value) < 2e-12
    checks["pi_over_ten_independent_layer_errors"] = {
        "nominal_rho":3,"each_layer_delta":0.10,"rho_range":["27/11","11/3"],
        "constant_ratio":value, "nominal_3_max_delta_at_original_target":"1/19",
        "recentered_nominal":float(np.sqrt(27/10*57/17)),
        "recentered_max_delta":float((np.sqrt(57/17)-np.sqrt(27/10))/
                                     (np.sqrt(57/17)+np.sqrt(27/10)))}
    exact_plateaus = tolerance_checks()
    checks["exact_plateau_cases"] = len(exact_plateaus)
    checks["exact_plateau_geometries"] = sum(row["checked_lengths"] for row in exact_plateaus)
    for name,rows in [("profiles",shapes),("copper_silicon",cu),
                      ("spatial_convergence",spatial),("rational_bin_optima",tables),
                      ("exact_plateaus",exact_plateaus), ("general_interval_designs",general_rows),
                      ("secant_design_example",node_rows)]:
        write_csv(args.out/(name+".csv"),rows)
    (args.out/"checks.json").write_text(json.dumps(checks,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"cu_si":cu,"checks":checks},indent=2))
    if args.figures:
        from figures import draw
        draw(args.out,syn,real,cu,shapes,spatial)

if __name__=="__main__":
    main()
