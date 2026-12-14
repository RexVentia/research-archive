# Adaptive half-line certificate for distances 13 and 14

The Hamiltonian, product tilts, natural-log asymmetry and units are those of the original article. The boundary field is at d=0. In the basis with the initial tilted spin as local vacuum, each configuration is a finite subset of the half-line. Write S_CC=(2√(p(1-p)))^|C|. The real sparse matrix M=8S⁻¹KS has integer entries. It flips site 0, moves each allowed nearest-neighbor defect with coefficient -4 and contains the diagonal from the field and from the bonds between unequal spins. The field coefficient on creation is 4; on annihilation it is 4 for p=1/2 and 3 for p=1/4. Every nonzero term in an applied column is generated, including all neighbors outside the current sparse support. The bit storage holds sites 0–127. An assertion stops immediately if any nonzero input to an evaluation would need an action beyond this capacity; the calculation does not impose a boundary there.

## A posteriori bound for the unbounded-chain state

Use grid Q=2^46 and steps h=1/4. With v∈[0,1] an approximate state is W(v)=S Σ z_j v^j / Q with degree 14. Coefficients z_j have signed integer real and imaginary parts. For numerical efficiency a recurrence coefficient is rounded and small coefficients are set exactly to zero. Which coefficients are retained is immaterial for validity. At every order 1≤j≤14, we compute the entire integer defect r_j=32j z_j+i Mz_(j-1). Integrating the residual of the polynomial on the exact Schrödinger equation bounds its state error increment by Σ ||S r_j||/(32j Q), plus ||S M z_14||/(32·15 Q) from the last coefficient. This follows by integrating j v^(j-1) over [0,1], then applying Duhamel's formula and unitarity. At the endpoint we sum all coefficients. The norm of coefficients discarded in thinning the endpoint is also added to the global error. The initial state has zero error. This approach tracks neither a numerical velocity assumption nor a fixed projected subspace.

The norm discount S_CC² equals 1 for p=1/2 and (3/4)^|C| for p=1/4. We bound the latter from above with a recursive dyadic ceiling of denominator 2^20; each summand and resulting integer square root and quotient are rounded upwards. The polynomial capping choices are recorded in the commands. They are not physics parameters. All sign decisions use the certified bounds.

## Qubit entropy from the moment tables

Stored mass, occupancy and paired amplitudes are accumulated exactly by particle number. The Python calculation inserts the exact weights S_CC² and normalizes once. If the unnormalized approximate state has error E, the normalized pure states have trace distance at most E, since the distance from the exact vector to the approximate vector's span is at most E. The squared fidelity of their local qubit reductions therefore remains at least 1−E² by monotonicity under partial trace.

For two qubits with Bloch vectors r and s, the squared fidelity is [1+r·s+√((1−|r|²)(1−|s|²))]/2. Thus the Euclidean distance between their augmented unit vectors (r,√(1−|r|²)) and (s,√(1−|s|²)) is at most 2E. Taking the absolute longitudinal component a, the magnitude of transverse components b and the coordinate c=√(1−|r|²) cannot increase this distance. Write f(a)=h((1−a)/2) for binary entropy h. The contrast C=f(a)−f(√(1−c²)) decreases separately with a and c. The program divides the admissible interval for a into ten rational strips, bounds c using the remaining squared distance in each strip, evaluates the two monotone corners with outwards rational entropy arithmetic, and combines their union. It intersects this result with the ordinary Bloch-coordinate interval for (a,b). The scalar square root and logarithm routines are the same as those in the original study. No floating-point integration enters these enclosures. The approximate square root initial guess in the C++ integer helper is corrected by exact integer inequalities.

## Reproduce

On a 64-bit Linux system with a C++17 compiler supporting 128-bit integers, Python, and NumPy:

~~~sh
g++ -std=c++17 -O3 -march=native -Wall adaptive.cpp -o adaptive
./adaptive 4 1400000 1400000 146 train_p4.csv 2>train_p4.log
./adaptive 2 3000000 3000000 146 train_p2.csv 2>train_p2.log
python verify.py
~~~

Do not compile with -DNDEBUG or use Python -O: keep the assertions active. The Python command alone reanalyzes the stored two compact moment tables and prints the outward-rounded signed gap intervals. The C++ invocation with 4 specifies p=4/8, and the invocation with 2 specifies p=2/8. The two following integer cutoffs thin small coefficients and small endpoint amplitudes in units of 1/Q. The final integer is the number of quarter steps.

For all verified distances the initial single-site gap is log(2)−h(1/4)>0. A strictly negative later interval gives a finite upper bound on the first reversal by continuity. An interval containing zero gives no sign decision.

### Uniform bound independent of the Hamiltonian

For arbitrary qubit states, the same construction yields a global Lipschitz bound. On the octant of the unit sphere in (a,b,c), the two contributions to C are f(a) and −f(√(1−c²)). The magnitudes of their spherical gradients are bounded by M = max_{0≤x≤1}√(1−x²) atanh(x). The maximum occurs where x atanh(x)=1. The two coordinate derivatives are both nonpositive and the inner product of the spherical gradients of the coordinates a and c is −ac. Hence the inner product of the contribution gradients is nonpositive, and the spherical gradient of C has length at most √2 M. This extends to the boundary by continuity. A shortest spherical arc between two vectors in the octant stays in the octant. Thus a global pure-state approximation with Euclidean error E gives |δC|≤2√2 M asin(E), for E<1. This model-independent estimate is weaker than the local intervals used in the output but avoids a logarithmic entropy penalty near pure states.

### Numeric records

At d=13, the rigorous intervals are [−0.03562683, −0.01453488] at θ=32 and [−0.07538616, −0.04349234] at θ=35. At d=14 the θ=35 interval includes zero. At θ=73/2 the d=14 interval is [−0.05048325, −0.01124420]. The two approximants then retain 21,981,698 and 10,434,841 configurations respectively. The complete half-line Hilbert space was never stored.

Three earlier intervals from the fixed-domain certificate overlap the present results at d=1,9,12. The auxiliary file spin_basis_crosscheck.csv gives values from the separate exploratory spin-basis N=260 simulation (bond dimension 24, symmetric step 1/8). These values alone are approximate. Run `python check_results.py` to verify the signs at the two additional distances, these overlaps, and the separate spin-basis numerical comparisons.
