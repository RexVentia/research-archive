# Directed certificate for the first limiting zero

Run on 64-bit Linux with MPFI 1.5, MPFR 4 and GMP. The small C ABI declaration in the source is used on platforms without the MPFI development header. Build without -DNDEBUG so failed assertions stop the verifier.

~~~sh
g++ -O2 -std=c++17 verify_root.cpp -o verify_root -l:libmpfi.so.0 -l:libmpfr.so.6 -lgmp
./verify_root
~~~

Write J_m=∫x^m tanh(x)sech(x)exp(−iτx²/2)dx, for m=2,4,6,8. P is Re(J₂ conjugate J₆), and differentiation inserts −ix²/2. Sines are accumulated with a positive sign internally and the product derivative accounts for this. The integrals are cut at 48. Since |tanh(x)sech(x)|≤2e^(−x), each tail is bounded by 2·2^(−69)m! Σ_(j=0)^m 48^j/j!. Complex Simpson quadrature of the real and imaginary components on [0,48] uses steps 1/32 (time interval cover) or 1/512 (root endpoints). All elementary operations and trigonometric ranges use 96-bit MPFI intervals. Decimal time endpoints are widened by a representable binary64 value on each side.

For the Simpson fourth derivative use Cauchy's bound on |z−x|=1. Since |sinh z|≤cosh(Re z) and |cosh z|≥cos(1)cosh(Re z), |tanh z sech z|≤8 exp(−|Re z|). For all enclosed real |τ|<0.2 the product with the oscillatory phase is bounded by 8 exp(1.2−0.8x). The remaining monomial is at most (x+1)^m. Its product with exp(−.8x) is bounded by (1.25m)^m exp(.8−m)≤(1.25m)^m 2^(2−m). Including 4! gives the rational majorant 768(1.25m)^m 2^(2−m). The integrated composite-Simpson error is bounded by 48 h^4/180 times this majorant per real or imaginary part. Thus analysis errors and interval evaluations of the sampled integrals are included separately.

root_certificate.txt records the full verification, including a positive lower bound on [0,.15], a negative upper bound on P' on [.15,.17], and the strictly opposite signs at .159844 and .159847. Displayed endpoints in that log are decimal printouts; only the sign is needed. The wider rounded intervals quoted in the report contain the printed and internal bounds.
