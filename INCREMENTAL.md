# Exact incremental DC contraction

Research implementation by soyo-seoul. Claude supplied the screened version and
Gemini the direct comparison. Both independently used a grounded inverse update.
For background see [Bravo-Hermsdorff and Gunderson, §3.2](https://proceedings.neurips.cc/paper/2019/file/cd474f6341aeffd65f93084d0dae3453-Paper.pdf#page=4).
[KPEX #1168](https://github.com/iic-jku/kpex/issues/1168) describes the cumulative
error problem. These experiments use synthetic graphs and have no KPEX dependency.
No mathematical priority is claimed.

## Invariant and proof

Ground the first protected port. Scale every conductance by the same positive
factor σ to obtain integer weights. Effective resistances in original units
are σ times the scaled values. The ground coordinate is represented by zero.
The grounded Laplacian is positive definite since the resistor graph is connected.
Fraction-free elimination therefore has positive leading pivots.

**Projection.** Let K be the grounded integer Laplacian, T = det K, M = adj K, and d = e_a − e_b. Shorting a and b imposes dᵀv = 0. Eliminating the Lagrange multiplier gives

Z′ = Z − Zd dᵀZ/(dᵀZd), where Z = M/T.

In scaled units with the Z inner product, R(p,q) = ‖e_p − e_q‖², and a short projects orthogonally to d.

**Integer form.** Let r = dᵀMd, w = Md, D_pq = M_pp + M_qq − 2M_pq and δ = w_p − w_q. In resistance-distance form, 2δ = D_pb + D_qa − D_pa − D_qb. Choose a unimodular change of voltage coordinates whose last new coordinate is the endpoint difference. Deleting that coordinate enforces the short and gives the contracted Laplacian. The last diagonal entry of the transformed inverse is r/T. The cofactor formula thus gives r as the contracted determinant, so T′ = r and

M′ = (rM − wwᵀ)/T, D′ = (rD − δ²)/T.

M′ is the contracted graph's adjugate (expanded to merged nodes), so it is an integer matrix and the division is exact.

**Cumulative guarantee.** Let β = b/c, with subscript 0 denoting the original network. For each original pair, define

s = c·T₀·D − (c−b)·D₀·T.

- s ≥ 0 is exactly R ≥ (1−β)R₀.
- Initially s = b·T₀·D₀ ≥ 0.
- Substitution gives s′ = (r·s − c·T₀·δ²)/T.

The code therefore accepts exactly when r·s ≥ c·T₀·δ² for every pair, which is `reduce_dc`'s test. By induction, labels and history match. Budgets never compound, because s always refers to R₀. Total loss telescopes to σ·Σδᵢ²/(Tᵢ₋₁Tᵢ).

**Safe screen.** Let m_p = min_{q≠p} s_pq and let h_p be p's largest |δ| to any port, attained at an extreme of w.

- *Accept:* if pair (p,q) violates, then C·h_p² ≥ C·δ² > r·s_pq ≥ r·m_p, and likewise for q. Both ports are therefore "risky", so checking only risky pairs misses nothing. If fewer than two are risky, the short is safe.
- *Reject:* a violation at the (min w, max w) pair is already conclusive.
- *Zero budget:* all slacks stay 0, so the O(k) extremes decide every candidate.

**Complexity (big-integer operations, k ports, m resistors).**

| Step | Cost |
|---|---|
| Setup | O(n³ + m) |
| Screened candidate | O(k) |
| Worst-case candidate | O(k²) |
| Accepted short | O(n²) |
| Total | O(n³ + mk² + m log m + number of capacitors) |

Dense matrices use O(n²) entries plus edge lists and outputs. Intermediate products can take three times the matrix bit bound plus budget bits. Entries of M have O(n(B + log m)) bits for B-bit scaled conductances, and slacks have about twice that plus the budget's bits. B can itself be large when resistance numerators share few factors. Very small or sparse networks may still favour the baseline.

**Standard ingredients.** Rank-one constrained inverses, the matrix-tree theorem, Bareiss-style exact division, resistance distance and Rayleigh monotonicity are all standard. We claim no novelty for the combination.

## Timing limits

[results.csv](results.csv) records a local Python 3.13.14 run. Each row uses the
median of three runs per method, rotating order, including setup and excluding
audit. All output fields must equal the full recomputation baseline. The direct
method also differs in matrix layout and scaling, so timing differences do not
isolate the effect of screening. The 20-node mixed-resistance chain shows
how common denominators can make both updates much slower. The 18-port
chain retained 35 of 36 nodes, so its timing gain says little about compression.
No extracted-net timing or AC guarantee is implied.
