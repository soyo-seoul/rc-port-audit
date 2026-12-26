# RC port audit

**[soyo-seoul](https://github.com/soyo-seoul) · [v0.2.0 release](https://github.com/soyo-seoul/rc-port-audit/releases/tag/v0.2.0) · [Credit and scope](CREDIT.md) · [Citation](CITATION.cff)**

Simplify a resistor-capacitor network and check how much the reduction
changes its electrical response. Choose a DC terminal-pair budget or an
AC impedance tolerance across a continuous frequency band.

**What does PASS cover?** `reduce_ac` checks the driving-point impedance
at node 1 only. Other protected pins stay distinct. To check simultaneous
port excitations, use the [multiport check](AC.md#multiport-check).

## AC example

The example removes one internal node and splits its capacitance between
the remaining pins. The drive sees at most 10% relative impedance error
from DC through 6.3 billion radians per second.

```text
Before   1 ── 2 Ω ── 2 ── 3 Ω ── 3 ── 50 Ω ── ground
                     │
                   100 fF
                     │
                   ground

After    1 ───────── 5 Ω ───────── 2 ── 50 Ω ── ground
         │                         │
       ≈60 fF                    ≈40 fF
         │                         │
       ground                    ground
```

The old pin 3 becomes pin 2. [Install from this checkout](#installation)
and run the following example.

```python
from rc_port_audit.ac import reduce_ac

net = (3, [(1, 2, 2), (2, 3, 3), (3, 0, 50)], [(2, 0, "1e-13")])
result = reduce_ac(net, [1, 3], hi=6_300_000_000, tol="0.10")
assert result["status"] == "PASS" and result["net"][0] == 2
```

On the current branch, `result["scope"]` and `result["certificate"]["scope"]`
both read `"driving-point"`. The v0.2.0 release predates these fields.
See [AC assumptions and examples](AC.md).

## Research notes

- [Passive matrix certificates](research/matrix/README.md) include 468 projection checks. [Cite note 3](research/matrix/CITATION.cff).
- [Second-order multiport certificates](research/residual/README.md) cover 162 SPEF nets. [Cite note 2](research/residual/CITATION.cff).
- [Two multiport RC families](research/separation/README.md) include proofs and a reproduction script.

## DC reduction

Short small resistors while limiting the cumulative loss in effective DC resistance
between every pair of protected terminals. Each proposed merge is compared with
the original network. A second solver independently checks the final result.

In [580 extracted resistor trees](benchmarks/README.md), both floating-point
filters matched the exact reducer at 1% and 10% budgets. The greedy reducer
removed 46 of 4,402 nodes at 1% and 296 at 10%. These measurements cover
DC only. Use the exact path for reference and read the [numerical assumptions](FILTERS.md)
before trying either experimental filter.

## Installation

Python 3.10+, standard library at runtime.
Install from this directory with `python -m pip install .`.

## DC example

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

## DC contract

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

Run `python verify_release.py` from the source checkout for the complete
unit suite. One test skips when the three external SPEF inputs are missing.
See [input hashes and instructions](benchmarks/README.md) to include it.
Use `python verify_release.py --require-spef` to require all three files.
The recorded release tests used CPython 3.13.14 on Windows.

For just the original reducer and independent solver, run

    python -m unittest rc_port_audit.reducer rc_port_audit.oracle test_opus test_neon

Includes 200 seeded small random networks and exact boundary tests.
Audit verifies terminal behaviour. It does not prove that the stated
resistor edits or the merge history produced the reduced network.
The random integration test additionally compares resistor rewiring.

## Incremental alternative

Use `from rc_port_audit import reduce_incremental` and substitute
`reduce_incremental(*args)` in the example. This opt-in method uses exact
integer matrix updates and may be slower on heterogeneous resistance values.
See the [proof and limitations](INCREMENTAL.md). Run the incremental checks and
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
