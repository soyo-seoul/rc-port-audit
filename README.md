# RC port audit

Local research prototype by **soyo-seoul**. Python 3.10+, standard library at runtime.
Install from this directory with `python -m pip install .`.

## Example

```python
from fractions import Fraction
from rc_port_audit import reduce_dc, audit

edges = [(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 4, 85)]
args = (5, edges, [], [0, 4], 0.1)
out = reduce_dc(*args)
check = audit(*args, out)
assert check["ok"] and check["max_rel_error"] == Fraction(9, 100)
assert out["n"] == 3
```

Shorting 4 and 5 ohms uses 9% of the original 100 ohms.
Shorting the next 6 would lose only 6/91 relative to the last step,
but 15% relative to the original. The reducer refuses that short.

## Contract

Use nodes 0 through n-1, lists of (u, v, positive value) in ohms and farads,
and at least two distinct ports. The resistors must connect all nodes.
Parallel edges are allowed. Inputs have no self-loops. Decimal text gives
the exact rational interpretation of floats. Supply Fraction for exact ratios.

The greedy reducer tries resistors in ascending order. Every accepted short
keeps all protected pairs within the supplied relative DC budget in [0,1).
It rewires capacitors and discards loops. The mapping gives the new ID for
each original node. Pair keys use sorted original IDs. The independent
solver recomputes port resistances from a grounded nodal system.
Audit checks the final electrical results and capacitor rewiring.
The history is informational. Tolerances default to zero. Positive
weight_tol also relaxes the budget check, so keep it zero for exact tests.

Full rational solves per candidate are expensive. Use this as a small-network
reference. No claim of optimal reduction, transient accuracy, AC accuracy,
industrial performance, novelty or peer review.

Claude Opus 5.6 supplied the reducer and Gemini Neon the independent
solver. Codex integrated the modules and aligned their numeric conventions.

## Reproduce the cross-checks

    python -m unittest rc_port_audit.reducer rc_port_audit.oracle test_opus test_neon

Includes 200 seeded small random networks and exact boundary tests.
Audit verifies terminal behaviour. It does not prove that the stated
resistor edits or the merge history produced the reduced network.
The random integration test additionally compares resistor rewiring.

## Incremental alternative

Use `from rc_port_audit import reduce_incremental` and substitute
`reduce_incremental(*args)` in the example. This opt-in method uses exact
integer matrix updates and may be slower on heterogeneous resistance values.
See the [proof and limitations](INCREMENTAL.md). Run the full suite and
the timing comparison from this checkout with

    python -m unittest rc_port_audit.reducer rc_port_audit.oracle rc_port_audit.incremental rc_port_audit.inc_neon test_neon test_opus test_incremental_neon test_incremental_opus
    python benchmark.py

## Floating-point filtering

For an opt-in trial with the same inputs as above, use

```python
from rc_port_audit import reduce_certified
stats = {}
filtered = reduce_certified(*args, stats=stats)
assert filtered == out
print(stats)
```

The [filter notes](FILTERS.md) cover numerical assumptions, exact fallback
and two experimental implementations. Reproduce the filter tests with

    python -m unittest rc_port_audit.filter_neon rc_port_audit.filter_opus test_filter_neon test_filter_opus
    python benchmark_filters.py

## Additional research experiments

- [Extracted DC networks](benchmarks/README.md) covers 580 selected SPEF nets.
- [Tree optimizer](TREE.md) finds an optimal set of shorts on a tree.
- [Multi-terminal screening](SCREEN.md) compares work counts on grids.

The additional scripts are checkout-only experiments. They are outside the
installable package. No external benchmark files are included.
