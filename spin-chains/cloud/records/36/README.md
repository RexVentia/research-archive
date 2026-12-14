# Numerical supplement

## First crossings and late-time ordering of entanglement asymmetry in locally quenched spin chains

The later sections on the joint XX limit, half-line sites 1–27 and continuous-time four-copy witnesses have their own [research files and replay instructions](research/README.md). The table below documents the original calculations retained in this version.

All times are expressed as θ = Jt and all entropies use natural logarithms. In the XX chain, x is the probability that the packet remains inside the observed block. In the XXX chain, d counts bonds from the perturbed site. The field acts at the end of the half-line or at site 0 on the infinite line.

Use Python 3.12 and install the recorded dependency versions with `python -m pip install -r requirements.txt`. Run the commands below from the directory containing this README. They write their outputs to `data/`, `baseline/results/` and `figures/`. The CSV files contain the values used in the manuscript and can be inspected without running the programs.

| Manuscript result | Programs and outputs |
| --- | --- |
| XX entropy threshold and signal, Sec. 2 and Discussion | `baseline/quantum_study.py` computes thresholds. `code/global_threshold.py` certifies the signs away from the root and brackets the root at the stated finite mismatch. See `baseline/results/thresholds.csv` and `data/threshold_certificate.csv`. `code/observable_check.py` independently diagonalizes the output density matrices and gives the gaps in `data/observable_check.csv`. |
| Passage times and Figs. 1–2, Secs. 2–3 | `code/figures.py` regenerates both vector figures and the fixed-block envelope checks. `code/passage_check.py` finds the first and last crossings on two independent meshes. See `data/fixed_block_*.csv` and `data/passage_check.csv`. The full-line envelope is checked in `data/xx_bulk_envelope.csv`. |
| Preparation-range optimization, Table 1 | `baseline/optimize_packet.py` computes the ballistic optimum. `baseline/finite_optimum.py` finds the separately optimized finite-block times. See `baseline/results/optimal*.csv` and `baseline/results/finite_opt*.csv`. These times are numerical estimates. |
| End field, Table 2 | `code/xxx_certificate.py` bounds the time-evolution and entropy errors and writes `data/xxx_halfline_certificate.csv`. `code/xxx_crosscheck.py` independently propagates 14 sites in the spin basis. |
| Interior field, Table 3, and extensions to eight bonds from an end field | `code/xxx_bulk_certificate.py` bounds the residual of the infinite-system evolution and evaluates the entropy using outward rounding. See `data/xxx_bulk_certificate.csv` (25 samples) and `data/xxx_extended_halfline.csv` (15 samples). `code/xxx_bulk_crosscheck.py` provides independent 19-site comparisons for both geometries. |

### XX chain

~~~sh
python baseline/quantum_study.py
python baseline/verify_threshold.py
python code/global_threshold.py
python baseline/optimize_packet.py
python baseline/finite_optimum.py
python code/figures.py
python code/passage_check.py
python code/observable_check.py
~~~

In the stored XX tables the column `order` denotes the power of the sine amplitude, equal to 2r + 1. T3 and T7 denote the ballistic passage-time coefficients for the speed-tail exponents 3 and 7. The fixed-block files use r = 0 for a single site and r = 1 for the three-site packet.

### XXX chain

~~~sh
python code/xxx_certificate.py
python code/xxx_crosscheck.py
python code/xxx_bulk_certificate.py
python code/xxx_bulk_certificate.py --half-line
python code/xxx_bulk_crosscheck.py
python code/xxx_bulk_crosscheck.py --half-line
~~~

In the extended tables, `state_error_A` and `state_error_B` bound each state-vector error before normalization. The quoted gap errors include normalization, both preparations and the entropy bounds. The infinite-chain sign statements use these certified enclosures. The separate 19-site comparison evaluates finite chains with a different basis and propagator. Additional finite-chain reference trajectories in `baseline/results/xxx18*.csv` can be regenerated with `python baseline/interacting.py` and `python baseline/interacting.py --steps 16`.

The checksums in `SHA256SUMS.txt` cover the archived files before any programs are run.
