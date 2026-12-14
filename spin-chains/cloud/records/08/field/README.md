# Distance witnesses on the half-line XXX chain

The end field is at site zero and distance counts bonds. The gap is the natural-log von Neumann charge asymmetry at one site for preparation p=1/2 minus that for p=1/4. The initial gap at every site is positive. Every strictly negative enclosure below therefore implies at least one crossing by its sample time. It gives an upper bound on the first crossing time and makes no assertion about later permanence.

Reproduce the first two extended witnesses using the original certificate from the manuscript:

~~~sh
OPENBLAS_NUM_THREADS=1 python far_probe.py 62 halfline_d9.csv 9@65/4
OPENBLAS_NUM_THREADS=1 python far_probe.py 76 halfline_d10.csv 10@21 9@65/4
~~~

The dependency files are xxx_bulk_certificate.py and xxx_certificate.py. The grid (2^46), time step (1/4), polynomial degree (14), integer overflow checks, shell norm residual, entropy remainder and outward rounding are the same as in Appendix C of the submission. Increasing the number of retained configurations affects the computational cost and error magnitude. The finite polynomial is compared by Duhamel’s formula against the exact half-line unitary including all omitted configurations.

A second implementation sharpens the conversion from state error to one-site entropy error. For an exact unit vector v, nonzero approximation w and ||v-w||<=e, the trace distance to w/||w|| is the sine of their Hilbert-space angle. This equals the distance to the line spanned by w, at most e. Partial trace is contractive. Consequently both the smaller one-site eigenvalue and the smaller diagonal probability vary by at most e (the eigenvalues of a traceless two-by-two Hermitian difference are plus/minus its trace distance). Intersect each resulting interval with [0,1/2] and apply increasing binary entropy to its endpoints, including outward rounding. The column extra_error_after_spectral_enclosure is zero because the uncertainty already enters these state-dependent intervals. No estimated error is subtracted from a final floating-point measurement.

~~~sh
OPENBLAS_NUM_THREADS=1 python sharp_probe.py 80 halfline_d11.csv 11@25 11@101/4 10@21
~~~

The independent, approximate finite-chain spin-basis calculation uses a symmetric sweep of exact exchange gates, truncated singular-value decompositions and half end-field kicks. It writes all sampled times to a separate CSV. This comparison alone gives no error guarantee for the infinite chain.

~~~sh
OPENBLAS_NUM_THREADS=1 python tebd_check.py --n 38 --bond 8 --steps 16
~~~

NumPy and SciPy are required. The scripts only use CSV, pathlib, fractions, math and argparse from the Python standard library in addition to these packages. Run without the Python -O flag to keep all range/overflow assertions enabled. The exploratory file scan.py uses a floating-point defect-basis projection to select times; it is not needed to reproduce a certified interval.

### Independent check and integer arithmetic audit

A second spin-basis comparison uses `python tebd_check.py --n 42 --bond 16 --steps 32 --stop 28`. It gives -0.012112605 at (d,θ)=(9,65/4), -0.031698744 at (10,21), and -0.027460659 at (11,25). All three lie in the corresponding rigorous intervals. The coarser N=38/bond=8 check differs at the fourth-to-fifth decimal level and the d=9 result falls outside the narrower cutoff-76 interval; this is expected of an unvalidated finite-chain/Trotter calculation and is why these approximations are reported separately.

Inside each time step the exact largest row sum of the integer matrix and the current maximum component bound the absolute sum of every sparse product by less than INT64_MAX/2. A separate check bounds each accumulated endpoint component before addition. The Euclidean-norm kernel rounds the absolute components upwards to multiples of a power of two until twice the vector length times the squared rounded component fits a signed 64-bit accumulator. No signed component enters the squared-norm sum before taking its absolute value. After this stage, square roots, all scalar error sums, the normalized state mass, reduced-state entries and the logarithm remainders use Python integers and Fractions. The outside shell is enumerated as part of the matrix for columns of the retained configurations; the assertion that interior columns cannot jump beyond the included shell is checked at runtime. Adjacent time steps have zero endpoint mismatch because each next polynomial starts from the exact sum of the previous integer endpoint coefficients. Every run used normal Python with these checks active.

### Fourth new distance

The run with cutoff 88 retained 1,776,845 configurations. Its two d=12 enclosures are [-0.02007876, -0.00675564] at θ=27 and [-0.02182571, -0.00600871] at θ=109/4. The same run gives tighter intervals at d=9,10,11. The N=42/bond=16 finite-chain calculation falls in the d=12 intervals; at d=9 its finite-step bias is larger than the width of the final cutoff-88 interval. The certified intervals use only the integer-residual calculation.

~~~sh
OPENBLAS_NUM_THREADS=1 python sharp_probe.py 88 halfline_d12.csv 12@27 12@109/4 11@25 10@21 9@65/4
~~~
