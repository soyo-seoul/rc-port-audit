# AC reduction and verification

[soyo-seoul](https://github.com/soyo-seoul) · RC Port Audit v0.2.0

## Model and guarantee

Use (n, resistors, capacitors) with n non-ground nodes numbered 1 through n.
Both element lists contain triples (u, v, value). Supply ohms and farads as
integers, Fractions or decimal strings. Ground is 0. Inject one ampere at
node 1 and use the complex voltage there as Z. The automatic reducer expects
one resistive load to ground, a connected resistor tree, and grounded
capacitors. It protects the drive, load and user-specified pins.

On the current branch, `reduce_ac` labels both the result and its
certificate with `scope="driving-point"`, including identity fallbacks.
The v0.2.0 release predates this label. Only a `PASS` indicates that a
reduction was accepted. Its guarantee at node 1 is

    |Zreduced(jw) - Zoriginal(jw)| <= tol |Zoriginal(jw)|

at every angular frequency from 0 through hi, including the endpoints.
Only the supplied lumped model is covered. This criterion says nothing
about other drives, transient delays, inductance or extraction accuracy.
Use 2π times a frequency in Hz to get rad/s. The examples round the upper
bound upward to 6,300,000,000 rad/s to include 1 GHz.

The controller uses a degree-one and degree-two restriction of the quick-node
rule in [TICER, Sheehan (1999)](https://websrv.cecs.uci.edu/~papers/compendium94-03/papers/1999/iccad99/pdffiles/03d_1.pdf).
It orders eligible nodes by C divided by total incident conductance.
It adds series resistances, distributes capacitance in proportion to
conductance and uses a dyadic grid for one share, assigning the remainder
to the other neighbor. This limits denominator growth. The acceptance
check runs on the resulting component values. This variant omits slow-node
elimination and keeps branching nodes until eligible.

The first attempt removes as many eligible internal nodes as possible.
If it fails or remains inconclusive, the controller retries shorter prefixes
of the same elimination sequence. Every attempt compares with the input.
The schedule can skip sizes and has no optimality guarantee. An
IDENTITY_FALLBACK returns the unreduced model. Check status, net, ports,
attempts and certificate. Returned ports follow the caller's order.
The low-level reduce_ticer callback is trusted. Prefer reduce_ac for the
built-in checks.

## Tree bound

Let G be the grounded conductance matrix and C the diagonal capacitance
matrix. Diagonalizing G^(-1/2) C G^(-1/2) shows that Z is a sum of
terms α/(1+jwτ) with α and τ nonnegative, including constant terms.
Write m_r = Σ α τ^r. The checker obtains m_0 through m_5 by solving
Gv_0 = e_1, Gv_1 = C v_0 and Gv_2 = C v_1 using two sweeps per solve.
Each sweep uses linear space and a linear number of rational operations.
Integer bit lengths and overall running time can grow with the input.

For x = w², A_r = Σ α τ^r/(1+xτ²) satisfies
0 ≤ A_r ≤ m_r and A_r = m_r − x A_(r+2). Real and imaginary
parts are A_0 and −w A_1. Subtract the two models' expansions before
bounding each remainder separately. For example the real difference is
Δm_0 − x Δm_2 + x² ΔA_4. Replacing ΔA_4 by −m_4 of the original
or by m_4 of the trial gives a concave lower and convex upper envelope.
Their outer extremes occur at endpoints. The fifth-order imaginary
envelope applies this reasoning to the factor multiplying w, retaining
zero in the interval when multiplying by w. Intersect these bounds with
the lower-order ones to bound the numerator.

The squared magnitude of the original impedance is nonincreasing in x.
Each pair of time constants a,b contributes a nonnegative multiple of
(1+xab)/((1+xa²)(1+xb²)), whose derivative is nonpositive for x ≥ 0.
At the upper endpoint h, Cauchy–Schwarz bounds the real part below by
m_0²/(m_0+h²m_2) and the absolute imaginary part below by
h m_1²/(m_1+h²m_3), taken as zero if m_1 vanishes. Combine them in
quadrature for a denominator bound. Squared comparisons use rational
arithmetic. A loose upper bound alone yields INCONCLUSIVE. A proven
violation at DC or h yields FAIL.

The public certify_large function takes (original, trial, hi, tol).
For inconclusive small cases reduce_ac tries certify_exact, which
interpolates determinant polynomials and checks signs between their
roots. It accepts at most 12 nodes per model. Exact rational inputs can
still be expensive. Use trusted, reasonably sized inputs.

## Multiport check

For small models use the following separate test after reduction.

```python
from rc_port_audit.ac import certify_multi, reduce_ac

a = (3, [(1,2,2), (2,3,3), (3,0,50)], [(2,0,"1e-13")])
p = [1,3]
out = reduce_ac(a, p, 6_300_000_000, "0.10")
report = certify_multi(a, out["net"], p, out["ports"], 0, 6_300_000_000, "0.10")
print(report["status"], report.get("witness"))
```

At each frequency this checks the Euclidean voltage error for every complex
port current i against tol times the original voltage norm for that i.
It tests positive semidefiniteness of tol² Z*Z − D*D, where D is the
impedance matrix difference and * denotes conjugate transpose. The
elementary symmetric coefficients of a Hermitian matrix are all nonnegative
exactly when its eigenvalues are all nonnegative. Clearing the positive
determinant denominators gives real polynomials in w². Exact interpolation
and polynomial sign checks decide the band. A witness search may run out
of splits after a violation has been proved. This can yield FAIL without
a witness. Use only small resistively grounded models. Polynomial degree,
rational coefficient sizes and costs grow rapidly. This routine has no
general time limit.

## Reproduction

From a source checkout, using Python 3.10 or later, run

    python benchmark_ac.py
    python benchmark_ac.py --spef .. --spice

The second command requires ngspice on PATH and the three separately
downloaded files in [sources.csv](benchmarks/sources.csv) in the parent
directory. Both commands accept --spice. The simulator checks 91 points
from 1 Hz to 1 GHz, scoring complex relative error. Its finite grid and
rounded netlist provide an independent numerical check. The certificate
uses rational component values over the continuous interval.

The limited SPEF adapter uses a single driver, distinct connection pins
and one 50 ohm load at the farthest other pin by path resistance. External
coupling is grounded. The extraction benchmark selects 4–45 nodes,
2–8 pins and tree resistances in the pinned files. It excludes chip-level
interactions. The parser targets these input conventions only.

## Measurements in v0.2.0

At a 10% driving-point budget over [0, 6.3e9] rad/s, the
[extracted results](benchmarks/ac_extracted.csv) cover 580 trees.
The 376 reductions comprise 364 tree-bound approvals and 12 exact
fallback approvals. The other 204 inputs retained their original
networks. The exact scalar checker also replayed the final pairs
for all 514 inputs of at most 12 nodes, including unchanged cases.
The largest sampled relative error was 8.6121% in ngspice 45.2.

|Input|Cases|Original nodes|Returned nodes|
|---|---:|---:|---:|
|Caravel clocking|110|729|725|
|OpenSTA I2C|330|2662|2048|
|Caravel user project|140|1011|719|
|Total|580|4402|3492|

The [synthetic results](benchmarks/ac_synthetic.csv) include chains
and binary trees with up to 10,000 nodes. The uniform cases share 100
ohms of total wire resistance and 0.1 pF of total capacitance. The varied
cases use deterministic milliohm and attofarad values. With 64 protected
pins the 10,000-node chain reduced to 64 nodes and the binary tree to
112. These are scalar certificates with distinct protected pins.
The synthetic tests do not establish multiport accuracy, large extracted
design performance or a simulator speedup. Large inputs with unrelated
rational denominators can be much slower.
