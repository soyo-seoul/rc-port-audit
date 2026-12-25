# Multi-terminal screening experiment

Local research by soyo-seoul. The CLI used Opus 5 for the initial prototype
after a model fallback. Opus 5.6 Max and Gemini Neon High independently
identified three issues. Codex integrated fixes to use active representatives,
reject disconnected networks and invalidate stale commitments. The second
mode computes original pair resistances together on first demand.

Run `python scale_screen.py` and `python -m unittest test_screen_review`.
The experimental Net constructor takes positive **conductances** as
integers or Fraction values. Use a connected graph, distinct protected
representatives and a Fraction budget in [0,1) for port preservation.
Commit only the latest accepted proposal. Avoid external mutation.
Full screening can still require quadratically many pair checks.
The dense rational solve is intended for small verification cases.



R₀ is resistance in `orig`. For each short (u,v), χ is the potential of the unit u→v flow in the then-current network, ρ = χ_u−χ_v, and δ = χ_s−χ_t.

1. **Drop.** By reciprocity, the unit s→t flow has u–v voltage δ. Subtracting δ/ρ times the u→v flow zeroes it, which solves the shorted network and lowers R(s,t) by δ²/ρ. So the total drop D sums δ²/ρ over commits plus the candidate, and a pair is violated iff D > βR₀.
2. **Lower bound.** Claimed boundaries are edge-disjoint. If s and t split at z, every cluster below z containing either separates them. R₀(s,t) is the energy of the unit s→t flow, which crosses each such cut and by Cauchy–Schwarz spends at least 1/(cut conductance) there. Summing, lam(z) ≤ R₀(s,t), so mu(z) ≤ R₀ for all pairs inside z.
3. **Upper bound.** Inside z, |δ| ≤ spread, so D ≤ U(z) + inc.
4. **No false accepts.** L1, L2 and the L3 skip each imply D ≤ β·mu or β·lam, hence D ≤ βR₀. Sorted χ makes both binary searches exact. Every pair reaches its split node unless L1 cleared a cluster containing it.
5. **No false rejects.** Rejection requires evaluating D > βR₀ exactly. ∎

## State after a short Each `propose` re-solves on the contracted network, and `commit` books U and history before contracting. R₀, lam and mu rightly stay fixed to the original network. Rebuilding the filter resets R₀, so j builds guarantee only (1−β)^j.

## Measured work

[Recorded run](benchmarks/screen.txt), 6x6 grid, six terminals and 12 proposals.
All three modes accepted four. Counts include initial resistance setup.

| Variant | Factorizations | RHS columns | Explicit pair checks |
|---|---:|---:|---:|
| Full recomputation | 13 | 78 | 195 |
| On demand | 26 | 26 | 124 |
| Batched original network | 13 | 18 | 139 |

The first filter doubles the number of matrix factorizations despite
performing fewer explicit comparisons. The batched approach includes 15
original pairs in its 139 checks. Group tests, sorting, binary searches
and history replay are extra. These are operation counts, not runtime
speedups. The baseline recomputes all pairs instead of using a rank-one
update, so this comparison does not isolate the benefit of grouping.
