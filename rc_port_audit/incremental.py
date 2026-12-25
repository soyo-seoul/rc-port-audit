"""incremental.py - exact incremental counterpart of reducer.reduce_dc.

M/T is the inverse of the integer-scaled Laplacian grounded at ports[0].
A short is a rank-one projection of M; divisions by T are always exact.
DC effective resistance only, with the same limitations as reducer.py.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm
import random
import unittest

from .reducer import _edges, _node, _number, _require_connected


def _adjugate(n, resistors, ground):
    """Return (M, T, scale) with grounded true inverse = scale * M / T."""
    top = lcm(*(edge[3].numerator for edge in resistors))
    weights = [top // e[3].numerator * e[3].denominator for e in resistors]
    common = gcd(*weights)
    M = [[0] * n for _ in range(n)]
    for (u, v, _, _), weight in zip(resistors, weights):
        c = weight // common
        M[u][u] += c
        M[v][v] += c
        M[u][v] -= c
        M[v][u] -= c
    for x in range(n):
        M[ground][x] = M[x][ground] = 0
    det = 1
    for k in range(n):  # in-place fraction-free Gauss-Jordan
        if k == ground:
            continue
        pivot_row, pivot = M[k], M[k][k]
        for i in range(n):
            if i != k and i != ground:
                f = M[i][k]
                M[i] = [(pivot * x - f * y) // det
                        for x, y in zip(M[i], pivot_row)]
                M[i][k] = -f
        pivot_row[k] = det
        det = pivot
    return M, det, Fraction(top, common)


def _floors(slack):
    return [min(s for j, s in enumerate(row) if j != i)
            for i, row in enumerate(slack)]


def _over_budget(w, r, slack, floor, C):
    """True iff some pair has r * slack[i][j] < C * (w[i] - w[j])**2."""
    lo, hi = min(w), max(w)
    if lo == hi:
        return False
    if r * slack[w.index(lo)][w.index(hi)] < C * (hi - lo) ** 2:
        return True
    risky = [i for i, x in enumerate(w)
             if r * floor[i] < C * max(x - lo, hi - x) ** 2]
    return any(r * slack[i][j] < C * (w[i] - w[j]) ** 2
               for i, j in combinations(risky, 2))


def reduce_incremental(n, resistors, capacitors, ports, budget):
    """Return the same result as reduce_dc without per-candidate solves."""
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
    M, T, scale = _adjugate(n, res, ports[0])

    def distance(p, q):
        return M[p][p] + M[q][q] - 2 * M[p][q]

    def resistances():
        return {(p, q): scale * Fraction(distance(p, q), T)
                for p, q in combinations(sorted(ports), 2)}

    before, history = resistances(), []
    C = limit.denominator * T
    slack = [[limit.numerator * T * distance(p, q) for q in ports]
             for p in ports]
    floor = _floors(slack)
    label, alive = list(range(n)), list(range(n))
    for u, v, _, _ in sorted(res, key=lambda edge: edge[3]):
        a, b = label[u], label[v]
        if a == b or (a in protected and b in protected):
            continue
        r = distance(a, b)
        w = [M[p][a] - M[p][b] for p in ports]
        if _over_budget(w, r, slack, floor, C):
            continue
        keep, drop = (b, a) if b in protected else (a, b)
        slack = [[(r * s - C * (x - y) ** 2) // T for s, y in zip(row, w)]
                 for row, x in zip(slack, w)]
        floor = _floors(slack)
        alive.remove(drop)
        shift = {x: M[x][a] - M[x][b] for x in alive}
        for i, x in enumerate(alive):
            for y in alive[:i + 1]:
                M[x][y] = M[y][x] = (r * M[x][y] - shift[x] * shift[y]) // T
        T = r
        label = [keep if x == drop else x for x in label]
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
            "mapping": mapping, "before": before, "after": resistances(),
            "history": history}


class IncrementalTests(unittest.TestCase):
    def test_differential(self):
        from .reducer import reduce_dc
        rng, values = random.Random(7), [1, 2, 7, 0.1, 2.5, "1/3", "1e3"]
        for trial in range(300):
            n = rng.randint(2, 8)
            res = [(v, rng.randrange(v), rng.choice(values)) for v in range(1, n)]
            res += [(*rng.sample(range(n), 2), rng.choice(values))
                    for _ in range(rng.randint(0, 2 * n))]
            rng.shuffle(res)
            args = (n, res, [(*rng.sample(range(n), 2), 1e-12)],
                    rng.sample(range(n), rng.randint(2, n)),
                    rng.choice([0, "1/100", 0.1, "1/3", 0.9]))
            with self.subTest(trial=trial, args=args):
                self.assertEqual(reduce_incremental(*args), reduce_dc(*args))

    def test_exact_budget_boundary(self):
        out = reduce_incremental(3, [(0, 1, 1), (1, 2, 9)], [], [0, 2], "1/10")
        self.assertEqual((out["history"], out["after"]), ([(0, 1)], {(0, 2): 9}))
