"""reducer.py - exact DC-bounded node merging for passive RC multigraphs.

reduce_dc() shorts resistors in increasing-resistance order. A short is kept
only if, for EVERY port pair, (R_original - R_new) / R_original <= budget.

Limitations:
* DC effective resistance only: no AC, transient, delay or moment guarantee.
  Capacitors are only rewired; those whose ends merge are dropped.
* The resistor graph alone must connect all n nodes. A node reached only
  through capacitors is DC-floating and is rejected.
* Greedy: no further single short fits the budget, but the node count is not
  necessarily the minimum possible.
* Exact rationals can grow large, and every candidate triggers a full
  re-solve, so this is a small-network baseline.
* Numbers are read via their decimal text: float 0.1 means exactly 1/10.
"""
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
import unittest


def _number(value, what):
    if isinstance(value, bool) or not isinstance(
            value, (int, float, str, Decimal, Fraction)):
        raise ValueError(f"{what}: expected a number, got {value!r}")
    try:
        return Fraction(value) if isinstance(value, (int, Fraction)) else Fraction(str(value))
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"{what}: not a finite number: {value!r}") from None


def _node(value, n, what):
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{what}: node must be an int, got {value!r}")
    if not 0 <= value < n:
        raise ValueError(f"{what}: node {value} is outside 0..{n - 1}")
    return value


def _edges(edges, n, kind):
    """Return validated (u, v, original value, exact value) tuples."""
    if not isinstance(edges, (list, tuple)):
        raise ValueError(f"{kind}: expected list or tuple")
    checked = []
    for i, edge in enumerate(edges):
        what = f"{kind}[{i}]"
        if not isinstance(edge, (list, tuple)) or len(edge) != 3:
            raise ValueError(f"{what}: expected (u, v, value)")
        u, v, value = edge
        _node(u, n, what)
        _node(v, n, what)
        if u == v:
            raise ValueError(f"{what}: self loop at node {u}")
        exact = _number(value, what)
        if exact <= 0:
            raise ValueError(f"{what}: value must be positive")
        checked.append((u, v, value, exact))
    return checked


def _require_connected(n, resistors):
    neighbours = [[] for _ in range(n)]
    for u, v, _, _ in resistors:
        neighbours[u].append(v)
        neighbours[v].append(u)
    seen, stack = {0}, [0]
    while stack:
        for y in neighbours[stack.pop()]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    if len(seen) != n:
        missing = min(set(range(n)) - seen)
        raise ValueError(f"resistor graph is disconnected: no path 0-{missing}")


def _connect(adj, a, b, g):
    adj[a][b] = adj[b][a] = adj[a].get(b, 0) + g


def _port_resistances(resistors, label, ports):
    """Exact resistance per port pair; each port must be its own label."""
    adj = {x: {} for x in set(label)}
    for u, v, _, ohms in resistors:
        if label[u] != label[v]:
            _connect(adj, label[u], label[v], 1 / ohms)
    # Star-mesh elimination of non-port nodes, lowest degree first.
    internal = set(adj) - set(ports)
    while internal:
        x = min(internal, key=lambda node: (len(adj[node]), node))
        internal.remove(x)
        star = list(adj.pop(x).items())
        if not star:
            raise ValueError("singular network: isolated internal node")
        total = sum(g for _, g in star)
        for a, _ in star:
            del adj[a][x]
        for (a, ga), (b, gb) in combinations(star, 2):
            _connect(adj, a, b, ga * gb / total)
    # Invert the port Laplacian, grounded at the first port.
    rest = ports[1:]
    m = len(rest)
    rows = [[sum(adj[p].values()) if p == q else -adj[p].get(q, 0)
             for q in rest] + [Fraction(int(p == q)) for q in rest]
            for p in rest]
    for k in range(m):
        pivot = rows[k][k]
        if pivot == 0:
            raise ValueError("singular network: ports are not connected")
        rows[k] = [x / pivot for x in rows[k]]
        for i in range(m):
            factor = rows[i][k]
            if i != k and factor:
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[k])]
    z = {(p, q): rows[i][m + j]
         for i, p in enumerate(rest) for j, q in enumerate(rest)}
    return {(p, q): z.get((p, p), 0) + z.get((q, q), 0) - 2 * z.get((p, q), 0)
            for p, q in combinations(sorted(ports), 2)}


def reduce_dc(n, resistors, capacitors, ports, budget):
    """Reduce an RC multigraph; see the module docstring for guarantees."""
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an int of at least 2")
    res = _edges(resistors, n, "resistors")
    cap = _edges(capacitors, n, "capacitors")
    if not isinstance(ports, (list, tuple)):
        raise ValueError("expected list or tuple of ports")
    ports = [_node(p, n, "ports") for p in ports]
    protected = set(ports)
    if len(ports) < 2 or len(protected) != len(ports):
        raise ValueError("ports must contain at least two distinct nodes")
    limit = _number(budget, "budget")
    if not 0 <= limit < 1:
        raise ValueError("budget must be in [0, 1)")
    _require_connected(n, res)

    label = list(range(n))
    before = _port_resistances(res, label, ports)
    after, history = before, []
    # One pass suffices: more shorts never raise a resistance (Rayleigh
    # monotonicity), so a rejected edge can never become acceptable later.
    for u, v, _, _ in sorted(res, key=lambda edge: edge[3]):
        a, b = label[u], label[v]
        if a == b or (a in protected and b in protected):
            continue
        keep, drop = (b, a) if b in protected else (a, b)
        trial = [keep if x == drop else x for x in label]
        now = _port_resistances(res, trial, ports)
        if all(before[k] - now[k] <= limit * before[k] for k in before):
            label, after = trial, now
            history.append((u, v))

    new_id = {p: i for i, p in enumerate(ports)}
    for x in label:
        new_id.setdefault(x, len(new_id))
    mapping = [new_id[x] for x in label]

    def rewire(edges):
        return [(mapping[u], mapping[v], value) for u, v, value, _ in edges
                if mapping[u] != mapping[v]]

    return {"n": len(new_id), "resistors": rewire(res),
            "capacitors": rewire(cap), "ports": [mapping[p] for p in ports],
            "mapping": mapping, "before": dict(before), "after": dict(after),
            "history": history}


class ReduceDCTests(unittest.TestCase):
    def test_cumulative_not_per_step(self):
        chain = [(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 4, 85)]
        out = reduce_dc(5, chain, [], [0, 4], 0.1)
        # A third short loses 6/91 < 10% per step, but 15% cumulatively.
        self.assertLess(Fraction(6, 91), Fraction(1, 10))
        self.assertEqual(out["history"], [(0, 1), (1, 2)])
        self.assertEqual(out["before"], {(0, 4): Fraction(100)})
        self.assertEqual(out["after"], {(0, 4): Fraction(91)})
        self.assertEqual(out["mapping"], [0, 0, 0, 2, 1])
        self.assertEqual(out["resistors"], [(0, 2, 6), (2, 1, 85)])

    def test_exact_decimal_boundary(self):
        chain = [(0, 1, 0.1), (1, 2, 0.2), (2, 3, 0.7)]
        out = reduce_dc(4, chain, [], [0, 3], 0.1)
        self.assertEqual(out["history"], [(0, 1)])
        self.assertEqual(out["after"], {(0, 3): Fraction(9, 10)})

    def test_parallel_edges_and_capacitors(self):
        res = [(0, 1, 1), (1, 0, 3), (1, 2, 99), (1, 2, 99)]
        cap = [(0, 1, 1e-12), (1, 2, 2e-12), (1, 2, 3e-12)]
        out = reduce_dc(3, res, cap, [0, 2], 0.02)
        self.assertEqual(out["before"], {(0, 2): Fraction(201, 4)})
        self.assertEqual(out["after"], {(0, 2): Fraction(99, 2)})
        self.assertEqual(out["resistors"], [(0, 1, 99), (0, 1, 99)])
        self.assertEqual(out["capacitors"], [(0, 1, 2e-12), (0, 1, 3e-12)])

    def test_every_port_pair_and_port_order(self):
        star = [(0, 3, 1), (1, 3, 10), (2, 3, 100)]
        self.assertEqual(reduce_dc(4, star, [], [2, 0, 1], 0.05)["history"], [])
        out = reduce_dc(4, star, [], [2, 0, 1], 0.1)
        self.assertEqual(out["ports"], [0, 1, 2])
        self.assertEqual(out["mapping"], [1, 2, 0, 1])
        self.assertEqual(out["after"], {(0, 1): 10, (0, 2): 100, (1, 2): 110})

    def test_bridge_with_zero_budget_removes_only_stub(self):
        res = [(0, 1, 1), (0, 2, 2), (1, 3, 2), (2, 3, 1), (1, 2, 1), (1, 4, 9)]
        out = reduce_dc(5, res, [], [0, 3], 0.0)
        self.assertEqual(out["history"], [(1, 4)])
        self.assertEqual(out["before"], {(0, 3): Fraction(7, 5)})
        self.assertEqual(out["after"], out["before"])

    def test_invalid_inputs(self):
        ok = [(0, 1, 1)]
        cases = [(2, [], [], [0, 1], 0.1), (3, ok, [(1, 2, 1)], [0, 1], 0.1),
                 (2, ok, [(0, 1, -1)], [0, 1], 0.1), (2, ok, [], [0, 0], 0.1),
                 (2, ok, [], [0, 2], 0.1), (2, ok + [(1, 1, 1)], [], [0, 1], 0.1)]
        cases += [(2, [(0, 1, x)], [], [0, 1], 0.1)
                  for x in (0, -1, float("inf"), float("nan"), True)]
        cases += [(2, ok, [], [0, 1], b) for b in (-0.1, 1.0, float("nan"))]
        for case in cases:
            with self.subTest(case=case), self.assertRaises(ValueError):
                reduce_dc(*case)


if __name__ == "__main__":
    unittest.main()
