# Maximum-cardinality contractions on resistor trees

Local research by soyo-seoul. Claude Opus 5.6 Max returned the optimizer
and Gemini Neon High provided a separate path-based verification harness.
The design uses the tree dynamic programming idea in the research prompt.
[Bernstein et al., section 4.1](https://arxiv.org/pdf/1705.04544#page=12)
already develop a closely related tree contraction algorithm. Treat this
as a port-restricted application without a claim of mathematical priority.

Run `python -m unittest tree_opt` and then `python tree_benchmark.py ../i2c.spef`.
The standalone function `tree_opt.optimize_tree(n, resistors, ports, budget)`
returns count and zero-based indices of edges to short. Connected trees,
positive rational resistances, a uniform relative budget below one and a
nonempty protected set are assumed. No capacitance or delay objective.

## Results

Across the [580 selected trees](benchmarks/README.md) at each of 1% and
10%, the greedy baseline attained the optimum contraction count every time.
The independent verifier checked every chosen path constraint and exhaustively
compared the 481 trees with at most ten nodes at each budget. Synthetic
examples show a strict advantage. Timing the selection function alone
excludes production of reduced netlists and resistance reports.
## Proof

**Reformulation.** Give edge e the weight w(e) = r(e)·(c(e) − β), where c(e) = 1 if contracted and 0 otherwise. A port pair is within budget iff its path's w-sum is ≤ 0.

**State.** Root the tree at a port. Let A be a part of the tree that meets the rest only at v.
- X_A(S) is the largest w-sum from any port in A to v, given contraction set S.
- F_A(k) is the minimum X_A(S) over sets S of size k that satisfy every pair inside A.

**Exchange lemma.** In a globally feasible S, replace S∩A with any internally feasible S′ of equal size and X_A(S′) ≤ X_A(S∩A). The result is still feasible:
- Pairs inside A hold by the choice of S′.
- Pairs outside A use no edge of A.
- For p in A and q outside, the path passes through v. Its sum is at most X_A(S′) + y_q ≤ X_A(S∩A) + y_q ≤ 0, where y_q is the unchanged sum from v to q. ∎

**Recurrence.**
- **Port at v:** F(0) = 0.
- **Crossing an edge of r ohms:** G(k) = min(F(k) − βr, F(k−1) + (1−β)r).
- **Joining A and B at v:** H(k) = min of max(F_A(i), F_B(j)) over i+j = k with F_A(i) + F_B(j) ≤ 0. Cross pairs all hold iff X_A + X_B ≤ 0. The test and the max are both monotone, so keeping only minima is enough.
- **Port-free branch:** its edges lie on no port-port path, so contract them all.

By induction the tables are exact. The optimum is the free edges plus the largest feasible k at the root. Uncontracting an edge never raises a sum, so F is nondecreasing and feasible counts form a prefix. That justifies the `break` and the `None` filter.

**Time.** Joining parts with s and t vertices costs at most s(t+1) ≤ 2st steps. Any two vertices are first united in exactly one join, so joins total at most n(n−1) steps. Edge crossings add O(n²). After scaling, integers have O(B) bits, where B is the total bit length of the input numerators and denominators.

**Why signed.** Take the path 0 –1Ω– 1 –9Ω– 2 with ports 0 and 2, β = 0.1, rooted at 0. Contracting the 1Ω edge is legal only because of the −0.9 slack below it, and clipping at zero loses that.

## Why greedy fails

Join port q to a hub by 2Ω, and add k ≥ 2 arms, each hub –3Ω– · –5Ω– port. Set β = 0.4.
- **q to an arm port:** length 10, may lose 4. That allows the 2Ω or the 3Ω edge, never both, and never the 5Ω.
- **Arm port to arm port:** length 16, may lose 6.4, so both 3Ω edges fit.

Smallest-first takes the 2Ω edge and stops at 1, while the optimum is all k of the 3Ω edges. The ratio is unbounded. Weighting by pairs crossed does not help, because every edge here lies on exactly k port pairs.
