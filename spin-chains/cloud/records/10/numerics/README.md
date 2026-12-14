# Nonasymptotic scan of the negative gap in the ferromagnetic half-line XXX protocol

This is a floating-point numerical experiment, distinct from the integer/rational certificates through d=12. The perturbed site is 0. Both preparations use the same Hamiltonian, with tilts p=1/2 and p=1/4 from the manuscript. The plotted quantity is the difference of the single-site von Neumann entanglement asymmetries in nats.

The code time-evolves MPS in the original spin basis on a finite open chain of N sites with symmetric end-field half kicks and a forward/backward exchange-gate sweep. Each individual two-site exchange evolution is evaluated exactly, up to floating-point precision. The algorithm truncates the singular-value decomposition to the indicated bond dimension and drops singular values below 1e-12. "Accumulated discarded weight" is a diagnostic and does not give an error bound for the entropy gap. The numerical time step, bond dimension and finite time horizon all limit conclusions.

The retained output best_gap.csv.gz is a standard wide CSV, with rows indexed by Jt=0.5,1,...,210 and columns indexed by d=0,...,259. It is produced by subtracting both tilts for N=260, bond dimension 24, step 1/8, at their common sample points. best_radius.csv and radii_all.csv.gz report the radius in each run. For margin a>0, this radius is the largest distance with at least one sampled gap below -a at or before T. Unobserved times can contain additional sign changes. The radius is set to -1 until the first sample below the selected margin.

Run from the unpacked folder using Python with NumPy, SciPy, pandas and matplotlib. The archived tables/figure can be viewed directly. To regenerate every raw file and repeat sensitivity comparisons:

~~~sh
export OPENBLAS_NUM_THREADS=1
for initial in .25 .5; do
  python spin_sweep.py --p "$initial" --n 144 --dim 8 --steps 4 --stop 108 --sample 2
  python spin_sweep.py --p "$initial" --n 144 --dim 16 --steps 4 --stop 108 --sample 2
  python spin_sweep.py --p "$initial" --n 144 --dim 16 --steps 8 --stop 108 --sample 2
  python spin_sweep.py --p "$initial" --n 144 --dim 24 --steps 12 --stop 108 --sample 2
  python spin_sweep.py --p "$initial" --n 260 --dim 16 --steps 6 --stop 210 --sample 2
  python spin_sweep.py --p "$initial" --n 260 --dim 24 --steps 8 --stop 210 --sample 2
done
python profile_report.py --write
python space_time_plot.py
~~~

On [35,90] the auxiliary fits use an offset plus a constant times the chosen time function. The scores are root mean square radius errors in sites on the forward test window (100,210]. These deterministic comparisons do not provide statistical error bars or fix an asymptotic exponent.

For the *exact* finite-chain dynamics there is an independent control on the influence of the far endpoint. Embed N sites in the half-line by appending undisturbed tilted spins. The residual produced by the missing bond can only occur if the rightmost defect has reached N-1. The original article's exponential-moment inequality bounds its norm by exp[-(N-1)mu+t sinh(mu)]. Duhamel's formula gives a state error at horizon T of at most exp[-(N-1)mu] (exp[T sinh(mu)]-1)/sinh(mu). Taking cosh(mu)=(N-1)/T gives less than 3.63e-10 at N=260, T=210, or 1.07e-8 at N=144, T=108. This bound does not cover time stepping or MPS truncation.
