# Updated results and reproducible checks

All directories below are relative to the directory containing this file. Run the commands from here. The half-line field is at distance zero, the original occupations are one half and one quarter, and time is measured in units of θ = Jt. Natural logarithms are used for all entropies. NumPy, SciPy, Matplotlib, SymPy and mpmath are needed for the full replay. Leave Python assertions enabled.

## Manuscript evidence

| Result | Data and method |
| --- | --- |
| Joint XX passage law, main text and Appendix D | `xx_crossover/joint-proof.md` derives the normalized band-edge polynomial and the inversion. `xx_crossover/check_joint.py` checks the Bessel recurrence with an independent image formula and writes 63 non-asymptotic comparisons. `xx_laguerre/` contains the independent expansion and checks including complex packets. |
| One negative witness for every original site from 1 to 27 | `witnesses_1_to_27.csv` lists distance, exact time, outward gap bound in nats, source file, source line and column. The original nearby-site tables are under `../data/`. `early_xxx/` contains the distance 9–12 certificate. `diagnostic/two_sites.py` encloses 13 and 14 from saved trajectories. In rows 20–27 a bound covering a whole closed cell also bounds its listed left endpoint. |
| Spatial moment and cost | `transport.md` gives the continuity equation and moment argument. `latest_evidence/baseline/input/prior/new-approach/front_cost.py` verifies the 6,521 entropy enclosures and the cost table. |
| Interacting half-line windows and first-passage brackets | `latest_evidence/README.md` describes source trajectories, accumulation and transfer errors; `latest_evidence/study/replay.py` rebuilds the previous numerical certificates from those readouts. The long-time runs inherit the binary64 residual and rounding budgets, followed by directed rational/integer enclosures. `latest_evidence/study/d27_cells.csv` preserves individual bounds, including gaps between the two certified negative windows. The embedded historical report predates this revision's d=26 certification. |
| New local-moment test | `diagnostic/pointwise26.csv` contains the U and V node bounds times 1,000,000. `diagnostic/nodes26.csv` gives the upper envelope of the convex per-node polynomial on the same integer grid. Column `100_40000` is β = 1 and a = 1/25. `nodes27.csv` and `nodes28.csv` record comparison runs in the same window; their positive upper bounds cannot establish either sign. |
| Comparison protocols | `coherence_average.md` and the report in `latest_evidence/report/` supply the torque estimate, weak-coherence comparison and explicit boundary-state example used to specify the remaining target. The uniform original tilts and the few-hole comparison states are different preparations. |

## Run the new checks

~~~sh
python diagnostic/check_revision.py
python xx_crossover/check_joint.py
python diagnostic/two_sites.py
python diagnostic/continuous_order.py --d 26 --out diagnostic/pointwise26.csv
python diagnostic/correlated_witness.py --d 26 --mode nodes --out diagnostic/nodes26.csv
python diagnostic/simpson_error.py diagnostic/nodes26.csv
python diagnostic/check_revision.py
python diagnostic/plot_windows.py late-windows.pdf
~~~

`continuous_order.py` reconstructs both Bloch covers at 49 times, rounds outwards and encloses every intervening time using the exact four-copy curvature. `correlated_witness.py` chooses vertices on the same two rectangles for every term. Its integer intermediates are bounded by the stated input grid and β range and remain below the signed 64-bit limit. `simpson_error.py` computes single-copy moments up to eighth order on nine sites, convolves independent centered energies and bounds the fourth derivative used for quadrature. The value printed as “Simpson_upper” alone excludes the integration remainder. The paper uses “window_upper”.

The three checks on the prior baseline, independent of the new mean calculation, can be run with the following commands.

~~~sh
python latest_evidence/baseline/input/prior/new-approach/front_cost.py
python latest_evidence/study/audit_summary.py
python latest_evidence/study/replay.py
~~~

The last command uses the bundled, previously recorded tensor trajectories and residuals. Regenerating the large tensor decompositions from scratch uses the archival checkpoints identified in `latest_evidence/README.md`. No finite set of saved samples addresses the sign at unbounded distance or at arbitrarily late times.
