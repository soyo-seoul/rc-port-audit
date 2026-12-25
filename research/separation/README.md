# When taking norms too early loses a uniform RC error bound

**[soyo-seoul](https://github.com/soyo-seoul)** · Research note 1 · RC Port Audit

A star reduction keeps the worst relative port error below 1.109% for any
number of ports of the form q = s², integer s ≥ 3. Even the best positive
diagonal scaling of a particular product bound gives more than 2% and
diverges with s. The gap comes from cancellation of the common voltage
before taking absolute values. A second example shows where taking
entrywise magnitudes already suffices.

## Reproduce

From this directory run the following with Python 3.10+ and the standard library.

    python certificate.py
    python check.py

The first command runs the estimator's internal checks. The second builds
13 network pairs and checks the 2% decision before rounding for display.
[Reference output](example.txt) lists family, integer parameter, port count,
original and reduced non-ground node counts and the computed upper bound.
The implementation uses outward rounding. The proofs below concern exact
arithmetic. Fixed precision may yield an inconclusive result at larger sizes.
This directory is independent of the installed package.

## Criterion and sufficient bound

All resistors form a tree including ground. Each capacitor connects a node
to ground. Grounded conductance G is positive definite, C is nonnegative
diagonal and P selects distinct ports. Write Z = Pᵀ(G+jωC)⁻¹P, Y = Z⁻¹
and R = Z(0). The positive definite Hermitian part of G+jωC guarantees
invertibility of the internal block and its Schur complement Y.
For original a and reduction b we seek, uniformly over 0 ≤ ω ≤ 1 in
normalized units, the worst ratio over nonzero complex currents i

    sup ‖(Zb−Za)i‖₂ / ‖Za i‖₂ = ‖E‖₂,    E = Zb ΔY,    ΔY = Ya−Yb.

This follows by setting v = Za i. All unmarked matrix norms below are
spectral. Vertical bars on matrices denote entrywise magnitudes.

With internal nodes I and ports p put H = −G_II⁻¹ G_Ip. Block elimination
and two applications of the resolvent identity give

    Y = Y₀ + jωY₁ + ω²M(ω)
    Y₁ = C_pp + Hᵀ C_I H
    M(ω) = Hᵀ C_I (G_II+jωC_I)⁻¹ C_I H.

An empty internal block gives M = 0. For x solving (G+jωC)x = b, taking
magnitudes row by row gives G|x| ≤ |b|. The grounded M-matrix and its
principal blocks have nonnegative inverses. Hence |Z| ≤ R, H ≥ 0 and
|M(ω)| ≤ M(0). With Δ denoting a minus b on coefficients, define

    F = Rb(ΔY₀ + jω ΔY₁)
    T = Rb[(ωYb₁ + ω²Mb(0)) |F| + ω²(Ma(0)+Mb(0))].

Using Zb−Rb = −Zb(Yb−Yb₀)Rb gives |E−F| ≤ T. Both |F| and T are
entrywise nondecreasing for ω ≥ 0 since the real and imaginary parts of F
are real constant and linear terms respectively. At ω = 1 we obtain

    sup ‖E‖ ≤ ‖ |F| ‖ + √(‖T‖₁ ‖T‖∞).

For A = |F| the first term is bounded above by the square root of
max_i (AᵀAx)_i/x_i for any positive x, by the maximum row sum after
diagonal similarity. The estimator includes x = 1 and takes a minimum.

## Star theorem

Let p = s²−1 be the number of leaves, q = p+1 and t = 1/(100s).
A hub port connects to ground through resistance 1/s. Each leaf port
connects to the hub through two series resistors of value 1/2, with
capacitance 4t at the midpoint. All ports have capacitance 2t.
Eliminate each midpoint, keeping a unit resistance and adding 2t to
each endpoint. The reduced hub has capacitance 2qt and each leaf 4t.

Write L for the unit star Laplacian, e for the hub vector, 1 for the
all-ones vector, and B for the matrix with zero hub row and leaf rows
eᵀ + eᵢᵀ. The hub is first. Both DC impedances equal
R = 11ᵀ/s + diag(0,I). The original internal block is 4I with
H given by the nonzero rows of B/2. Consequently

    ΔY = −jωtL + ω²t²|L|/(1+jωt),    |L| = BᵀB.

Since 1ᵀL = 0, at ω = 1 we get |F| = tB and F*F = t²L.
Changing the sign of the hub coordinate maps L to |L| by similarity.
The eigenvalues of L are 0 on constants, 1 on leaf differences and q
on (p,−1,…,−1). Thus ‖F‖ = ‖ |F| ‖ = 0.01. Direct row and column sums give

    T = t²R(4B+|L|)
    ‖T‖₁ = t²p(6s+5),    ‖T‖∞ = t²(12p/s+10)
    √(‖T‖₁ ‖T‖∞) < √2 · 10⁻⁴ (6+5/s) < 0.001085.

The reverse triangle inequality at the endpoint and the uniform bound
place the worst error between 0.008915 and 0.011085. Even using only
x = 1 yields t√(2p) + 0.001085 < 0.01523 as an upper bound.

### Why three comparison bounds cannot certify 2%

All calculations below are at ω = 1. Let v = Zb e. Its leaves have
voltage v₀/(1+4jt) and its hub voltage is

    v₀ = 1/[s + 2jqt + p·4jt/(1+4jt)].

The denominator has magnitude at most 1.06s, so
‖v‖ ≥ 1/(1.06√(1+16t²)) > 0.94. Also
|ΔY₀₀| = pt√(1+4t²)/√(1+t²) ≥ pt.

1. For **every** positive diagonal D, including frequency-dependent choices,
   ‖Zb D‖ ‖D⁻¹ ΔY‖ ≥ ‖v‖ |ΔY₀₀| > 0.94pt > 0.0083s.
   Test the first factor on e and use the hub entry of the second.
   The hub scaling cancels.
2. The entrywise bound ‖ |Zb| |ΔY| ‖ has the same lower bound by
   retaining just the hub contribution to the hub column.
3. On leaf differences the admittances are a = 2+2jt−1/(1+jt)
   and b = 1+4jt. Since |a−b| ≥ t, |a| ≤ 1+3t and |b| ≤ 1+4t,
   we have ‖Zb−Za‖ ≥ |1/a−1/b| > 0.97t. The Hermitian part of Ya
   dominates L since |L| is positive semidefinite. Hence
   ‖Zb−Za‖ ‖Ya‖ > 0.0097s.

Each lower bound exceeds 0.02 already at s = 3. An upper bound exceeding
the budget leaves the decision open. The physical reduction meets the budget.

## Shunt example

Set n = k², integer k ≥ 2. Ground the hub through resistance n^(−3/2),
attach n−1 leaf ports through unit resistors and put unit capacitance
on all ports. Attach n additional internal nodes to the hub through
resistance τ = 0.01 each with unit shunt capacitance. Lump these capacitors
onto the hub, removing the internal nodes. Direct elimination gives

    ΔY = nω²τ eeᵀ/(1+jωτ),    F = 0,    T(1) = τ 1eᵀ/√n.

The uniform Schur bound is τ. At ω = 1 a leaf difference gives
‖Zb‖ ‖ΔY‖ ≥ nτ/√(2(1+τ²)) > 0.02. The entrywise comparison is exact
here since ΔY has just one nonzero entry.

## Application of a published projection bound

[Leiter and Zelazo, Theorem 1 and Proposition 1, equations (9)–(15)](https://arxiv.org/pdf/2112.15182#page=3)
factor a projection error and bound its absolute H-infinity norm by
a product of three norms. Here we adapt those factors to the shunt
example. The pointwise weighting below is our specialization. It gives
the comparison more information than multiplying the original bound
by ‖Ya‖. We make no assertion about alternative factorizations.

Use the original 2n-dimensional shunt network with unit capacitances.
Let U copy the hub voltage onto all twig nodes and preserve the ports.
Then UᵀU = Cb, UᵀGU = Gb and UᵀP = I. Projection onto the columns of
U using U Cb^(−1/2) produces exactly Zb. Both state matrices are
symmetric negative definite. Let Q have orthonormal columns spanning
the orthogonal complement of U. Here QᵀP is nonzero, so we use the general product theorem and retain its direct terms. At ω = 1 put

    K = G+jI,   h = QᵀP e,   M = Qᵀ K⁻¹ Q,
    Γ = Qᵀ(P−K U Zb) = j(n+1) h eᵀ Zb.

For the last equality use QᵀU = 0, GU = P Gb and
QᵀP = h eᵀ. These are the factors from the paper up to signs and
notation. Indeed the residual P−K U Zb is orthogonal to U. Expanding
its transpose times K⁻¹ times itself yields Za−Zb = Γᵀ M Γ.
Our pointwise product upper bound for ‖E‖ is therefore

    B = ‖Γ‖ ‖M‖ ‖Γ Ya‖.

Since ‖h‖² = n/(n+1), symmetry gives ‖Γ‖ = √(n(n+1)) ‖Zb e‖.
Also ‖Γ Ya‖ ≥ 0.99 √(n(n+1)) by ‖E‖ ≤ 0.01 and Zb Ya = I+E.
A difference of two twig coordinates lies in the range of Q and is
a G-eigenvector of eigenvalue 100, so ‖M‖ ≥ 1/√10001.
Solving for the hub voltage gives

    d = n^(3/2) + j(n+1) + (n−1)(1+j)/2,
    ‖Zb e‖ = √((n+1)/2) / |d|,
    B ≥ 0.99 n(n+1) √((n+1)/2) / (√10001 |d|).

For n = 4, |d|² = 132.5 and this exceeds 0.027. For n ≥ 9,
|d| ≤ n^(3/2) + 2n ≤ (5/3)n^(3/2), so B > 0.004n.
Thus even this pointwise product exceeds the budget at one frequency.
The shunt example isolates lost directional information. Its first-order
difference is zero, so it does not demonstrate signed first-order cancellation.


## Scope and prior work

[Sheehan's TICER](https://websrv.cecs.uci.edu/~papers/compendium94-03/papers/1999/iccad99/pdffiles/03d_1.pdf)
is prior work on local RC elimination. [Yao, Zheng and Zhou](https://doi.org/10.1007/s00034-023-02306-5)
report first-order asymptotic accuracy in their abstract. We have not checked
their full proof. The matrix ingredients, including cancellation and
diagonal scaling, are classical.

The comparisons above use specified inequalities. For example, converting
an absolute inverse-error estimate by multiplying by ‖Ya‖ incurs at least
the third comparison value. The same [inverse perturbation theory](https://arxiv.org/pdf/1204.4916#page=3)
can also succeed if applied after forming a signed product. Indeed
Za(Yb−Ya) = (I+E)⁻¹−I has norm r ≤ ‖E‖/(1−‖E‖), so the bound r/(1−r)
is below 0.02 on the star using the proved estimate for E. This observation
does not provide an independent cheap way to estimate r.

The element values vary with size. Neither example establishes typical
performance on extracted networks, priority, or superiority over a named
RC algorithm. All frequencies and component values are normalized.

## Attribution

Cite **soyo-seoul, When taking norms too early loses a uniform RC error
bound, RC Port Audit, research-separation-v1**. Project direction, choice of
comparison and publication by soyo-seoul. Claude Opus developed the star
example and estimator, Gemini Neon developed the shunt example, and the
models reviewed each other's mathematics. Codex coordinated the comparisons,
assembled the proof and ran the checks. These AI-assisted checks have not
undergone external peer review or formal verification.
