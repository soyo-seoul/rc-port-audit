# Floating-point filters for terminal DC resistance

Local experiments by soyo-seoul. The exact reducer remains the reference.
All methods use the same exact budget, sorting and protected ports. The
floating-point step decides whether a proposed short stays within the
original budget for every terminal pair. It does not replace the exact
resistance values returned to the caller.

## Two-sided elimination (Gemini Neon High)

The interval method encloses scaled conductances and uses lower and upper
copies of the contracted graph. Each pass eliminates internal nodes and
recursively retains overlapping groups of ports. Splitting the remaining
ports into three parts and retaining each union of two parts covers every
pair. The strict inequalities leave ties to the exact solver.

For exact `before` and `limit`, `before[k] - now[k] <= limit * before[k]` is algebraically equivalent to $G'_k \le T'_k := 2^s / ((1 - \text{limit}) \cdot \text{before}[k])$, where scaling all conductances by $2^s$ leaves all resistance ratios invariant. `_enclose` brackets each positive `Fraction` in `[2^-960, 2^960]` and verifies `lo <= frac <= hi` via exact rational comparison.

Under IEEE 754 binary64 round-to-nearest-even ($u = 2^{-53}$), every checked positive result `y = RN(z)` in `[2^-960, 2^960]` is strictly normal, so $(1 - u)y \le z \le (1 + u)y$. Hence `RN(y * (1 - 2u)) < z < RN(y * (1 + 4u))`; similarly, for normal `q = RN(hi_g / s)` and `p = RN(q * lo_g)`, `RN(p * (1 - 8u)) < hi_g * lo_g / s < RN(p * (1 + 8u))`.

In the decoupled lower pass (`up=False`), star sums round up while fill-ins and parallel sums round down, so every eliminated graph $H_t^-$ satisfies $0 < g_e^{(t)-} \le \tilde{g}_e^{(t)-}$ relative to exact star-mesh (Kron) elimination $\tilde{H}_t^-$ of $H_{t-1}^-$. Since exact Kron elimination preserves port effective conductances and Rayleigh's monotonicity law ensures effective conductance is non-decreasing in all branch conductances, induction yields $G_{\text{lo}}(k) \le G'_k$, and symmetrically $G'_k \le G_{\text{hi}}(k)$ for `up=True`. Strict checks `G_lo(k) > T_hi(k)` certify rejection, `G_hi(k) < T_lo(k)` for all `k` certify acceptance, and any ambiguity, exact boundary, overflow, underflow/tiny, or `NaN` fails closed to exact `_port_resistances`.

The proof assumes CPython with IEEE 754 binary64, gradual underflow,
round-to-nearest ties-to-even, and no fast-math transformations. Positive
intermediate results that pass the guards are far from subnormal.
A rounded zero or overflow in the positive product cannot return to the
guarded range by multiplication with a factor close to one. These
assumptions are not tested by the module. Use reduce_dc if unsure.
This argument has not been formally verified.

## Comparisons

Run `python benchmark_filters.py` to reproduce the [timing table](filters.csv).
Three repetitions per synthetic network, rotating execution order. Timings
include all exact work in the reducer and exclude the independent audit.
Every result dictionary must match the baseline. Counts cover only attempted
shorts, excluding loops and pairs of protected nodes. The fallback count
excludes mandatory initial and final reporting work. The zero-budget star
is an adverse case. Repeated equalities make it slower than the baseline.

## Prior work

The approach uses established techniques. See [Kron reduction](https://arxiv.org/abs/1102.2950),
[accurate Laplacian computations](https://doi.org/10.3390/math12223491),
[verified sparse solvers](https://www.reliable-computing.org/reliable-computing-19-pp-127-141.pdf)
and [floating-point filters](https://arxiv.org/abs/2208.00497). These sources
address related components. No priority claim is made.

## Experimental energy filter (Claude Opus 5.6)

The alternative in `rc_port_audit.filter_opus` caches a floating-point
factorization until an accepted contraction changes the graph. A trial
voltage vector x for injection b gives the lower estimate 2 bᵀx − xᵀLx.
The missing energy equals the energy of the optimal flow for residual
b − Lx. Routing that residual along a spanning tree bounds it from above.
Cauchy–Schwarz bounds the error in the square root of the rank-one loss
by the square root of this energy gap. A direct edge and a network with
all other nodes shorted bound the candidate conductance. Ambiguous cases
can trigger an additional solve and ultimately the exact fallback.

The implementation assumes faithful sqrt and fsum in addition to the
binary64 assumptions above. Power-of-two scaling and conservative margins
account for rounded conductance aggregation. A spread above 200 in the
input resistance bit exponents or a node-plus-resistor count of at least
2^20 disables this path. Peer review prompted a strict acceptance test,
a guard against squaring very small lower bounds and caching failed
preparation until the graph changes. The rounding constants lack a
complete independently verified error proof. Treat this as a performance
experiment. Only the two-sided elimination version is exported at package level.

Gemini and Claude reviewed each other's work. Codex integrated changes
and ran the tests. This is AI-assisted review without external peer review.

A subsequent [rounding analysis](ENERGY.md) records the conditional bounds,
the corrections from cross-review and the caller assumptions. Run
`python -m unittest test_energy_bounds` for adversarial cases.
The energy path remains experimental pending external review.
