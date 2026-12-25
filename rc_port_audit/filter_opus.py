"""rc_port_audit - experimental energy filter, see FILTERS.md for assumptions."""
from fractions import Fraction
from heapq import heapify, heappop, heappush
import math
import random
import unittest

from .reducer import (_connect, _edges, _node, _number, _port_resistances,
                      _require_connected, reduce_dc)

_EPS = 2.0 ** -49                 # 16 unit roundoffs
_TINY = 2.0 ** -400               # dominates every underflow error
_UP, _DOWN = 1 + 2.0 ** -30, 1 - 2.0 ** -30
_FAILURES = (ArithmeticError, ValueError)


def _scaled_network(n, res):
    """Float conductances after exact power-of-two scaling, or (None, None)."""
    exps = [r.numerator.bit_length() - r.denominator.bit_length()
            for _, _, _, r in res]
    low, high = min(exps), max(exps)
    if high - low > 200 or n + len(res) >= 2 ** 20:
        return None, None
    scale = Fraction(2) ** -((low + high) // 2)
    adj = {x: {} for x in range(n)}
    for u, v, _, ohms in res:
        _connect(adj, u, v, float(1 / (ohms * scale)))
    return adj, scale


def _thresholds(before, limit, scale, count):
    """Outward-rounded limits (p, q, accept_at_least, reject_below)."""
    slop, out = Fraction(count + 4, 2 ** 51), []
    for (p, q), ohms in before.items():
        t = (1 - limit) * ohms * scale
        out.append((p, q, math.nextafter(float(t * (1 + slop)), math.inf),
                    math.nextafter(float(t * (1 - slop)), 0.0)))
    return out


def _factor(adj, ground):
    """Subtraction-free star-mesh elimination, lowest degree first."""
    work = {x: dict(star) for x, star in adj.items()}
    heap = [(len(star), x) for x, star in work.items() if x != ground]
    heapify(heap)
    steps = []
    while heap:
        degree, x = heappop(heap)
        if x not in work or degree != len(work[x]):
            continue
        star = list(work.pop(x).items())
        total = math.fsum(g for _, g in star)
        shares = [(y, g / total) for y, g in star]
        steps.append((x, total, shares))
        for y, _ in star:
            del work[y][x]
        for i, (a, share) in enumerate(shares):
            row = work[a]
            for b, g in star[:i]:
                row[b] = work[b][a] = row.get(b, 0.0) + share * g
        for y, _ in star:
            if y != ground:
                heappush(heap, (len(work[y]), y))
    return steps


def _solve(n, ground, steps, p, q):
    """Approximate potentials for unit current p -> q (accuracy not assumed)."""
    x = [0.0] * n
    x[p], x[q] = 1.0, -1.0
    for node, _, shares in steps:
        flow = x[node]
        if flow:
            for y, share in shares:
                x[y] += flow * share
    x[ground] = 0.0
    for node, total, shares in reversed(steps):
        value = x[node] / total
        for y, share in shares:
            value += share * x[y]
        x[node] = value
    return x


def _tree(adj, root):
    """Maximum-conductance spanning tree as (node, parent, g), root first."""
    seen, tree = {root}, []
    heap = [(-g, y, root) for y, g in adj[root].items()]
    heapify(heap)
    while heap:
        g, x, parent = heappop(heap)
        if x not in seen:
            seen.add(x)
            tree.append((x, parent, -g))
            for y, h in adj[x].items():
                if y not in seen:
                    heappush(heap, (-h, y, x))
    return tree


def _enclose(net, x, p, q):
    """(low, high, gap) for R_pq of the float network, for ANY potentials x."""
    edges, tree, slops = net[3:6]
    r = [0.0] * len(x)
    r[p], r[q] = 1.0, -1.0
    size, terms = [abs(value) for value in r], []
    for u, v, g in edges:
        d = x[u] - x[v]
        t = g * d
        terms.append(t * d)
        r[u] -= t
        r[v] += t
        t = abs(t)
        size[u] += t
        size[v] += t
    flow = [abs(a) + s * m + _TINY for a, s, m in zip(r, slops, size)]
    gap = 0.0
    for node, parent, g in reversed(tree):
        f = flow[node]
        gap += f * f / g
        flow[parent] += f
    gap *= _UP
    drop, energy = x[p] - x[q], math.fsum(terms)
    middle = 2 * drop - energy
    error = _EPS * (2 * abs(drop) + energy) + _TINY
    if not middle + error + gap < 2.0 ** 400:
        raise ArithmeticError("no finite enclosure")
    return middle - error, middle + error + gap, gap


def _prepare(n, adj, ground, limits):
    steps = _factor(adj, ground)
    edges = [(u, v, g) for u in adj for v, g in adj[u].items() if u < v]
    slops = [(len(adj.get(x, ())) + 8) * 2.0 ** -52 for x in range(n)]
    pairs = []
    net = (n, ground, steps, edges, _tree(adj, ground), slops, pairs)
    for p, q, accept, reject in limits:
        x = _solve(n, ground, steps, p, q)
        low, high, gap = _enclose(net, x, p, q)
        pairs.append((x, low, high, math.sqrt(gap) * _UP, accept, reject))
    return net


def _decide(net, adj, a, b):
    """True/False if certified, None if ambiguous."""
    k_low = adj[a][b]
    sa = sum(g for y, g in adj[a].items() if y != b)
    sb = sum(g for y, g in adj[b].items() if y != a)
    k_high = k_low + (sa * sb / (sa + sb) if sa and sb else 0.0)
    for refine in (False, True):
        if refine:
            low, high, _ = _enclose(net, _solve(*net[:3], a, b), a, b)
            if not low > 0:
                return None
            k_low = max(k_low, _DOWN / high)
            k_high = min(k_high, _UP / low)
        root_low, root_high = math.sqrt(k_low) * _DOWN, math.sqrt(k_high) * _UP
        certain = True
        for x, low, high, fuzz, accept, reject in net[6]:
            d = abs(x[a] - x[b])
            least, most = d * root_low - fuzz, d * root_high + fuzz
            if least > 2.0**-500 and high - least * least * _DOWN < reject:
                return False
            if not low - most * most * _UP > accept:
                certain = False
        if certain:
            return True
    return None


def reduce_certified(n, resistors, capacitors, ports, budget, *, stats=None):
    """Same result as reducer.reduce_dc; stats counts how decisions were made."""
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
    label, history, net = list(range(n)), [], None
    before = after = _port_resistances(res, label, ports)
    counts = {"accepted": 0, "rejected": 0, "fallback": 0}
    adj, scale = _scaled_network(n, res)
    limits = _thresholds(before, limit, scale, len(res)) if adj else None
    for u, v, _, _ in sorted(res, key=lambda edge: edge[3]):
        a, b = label[u], label[v]
        if a == b or (a in protected and b in protected):
            continue
        keep, drop = (b, a) if b in protected else (a, b)
        trial = [keep if x == drop else x for x in label]
        verdict = now = None
        if adj and net is not False:
            try:
                net = net or _prepare(n, adj, ports[0], limits)
                verdict = _decide(net, adj, a, b)
            except _FAILURES:
                if net is None:
                    net = False  # Retry preparation only after the next accepted short.
                verdict = None
        if verdict is None:
            counts["fallback"] += 1
            now = _port_resistances(res, trial, ports)
            verdict = all(before[k] - now[k] <= limit * before[k] for k in before)
        else:
            counts["accepted" if verdict else "rejected"] += 1
        if verdict:
            label, after, net = trial, now, None
            history.append((u, v))
            if adj:
                for y, g in adj.pop(drop).items():
                    del adj[y][drop]
                    if y != keep:
                        _connect(adj, keep, y, g)
    if after is None:
        after = _port_resistances(res, label, ports)
    if isinstance(stats, dict):
        stats.update(counts)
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


class CertifiedTests(unittest.TestCase):
    def check(self, *args):
        stats = {}
        got = reduce_certified(*args, stats=stats)
        self.assertEqual(repr(got), repr(reduce_dc(*args)))  # types, order too
        return stats

    def test_differential(self):
        rng = random.Random(7)
        for _ in range(150):
            n = rng.randint(2, 9)
            ends = [(rng.randrange(v), v) for v in range(1, n)]
            ends += [rng.sample(range(n), 2) for _ in range(rng.randint(0, n))]
            res = [(u, v, f"{rng.randint(1, 99)}e{rng.randint(-6, 6)}")
                   for u, v in ends]
            ports = rng.sample(range(n), rng.randint(2, min(n, 4)))
            self.check(n, res, [(0, n - 1, 0.1)], ports,
                       rng.choice([0, 0.01, 0.2, "1/3", 0.9]))

    def test_exact_boundary(self):
        res, quarter = [(0, 1, 1), (1, 2, 3)], Fraction(1, 4)
        self.assertEqual(self.check(3, res, [], [0, 2], quarter),
                         {"accepted": 0, "rejected": 0, "fallback": 1})
        below = self.check(3, res, [], [0, 2], quarter - Fraction(1, 10 ** 30))
        self.assertEqual(below["fallback"], 1)

    def test_extreme(self):
        wide = [(0, 1, "1e-300"), (1, 2, 1), (2, 3, "1e300")]
        self.assertEqual(self.check(4, wide, [], [0, 3], 0.1),
                         {"accepted": 0, "rejected": 0, "fallback": 2})
        tiny = [(i, i + 1, f"{i + 1}e-3000") for i in range(5)]
        self.assertEqual(self.check(6, tiny, [], [0, 5], 0.1),
                         {"accepted": 1, "rejected": 4, "fallback": 0})

    def test_enclosure_holds_for_bad_potentials(self):
        rng = random.Random(3)
        res = _edges([(0, 1, 1), (1, 2, 4), (2, 3, 2), (3, 0, 8), (0, 2, 2)],
                     4, "resistors")
        exact = _port_resistances(res, [0, 1, 2, 3], [0, 3])[0, 3]
        adj, scale = _scaled_network(4, res)
        net = _prepare(4, adj, 0, [])
        for noise in (0, 1e-12, 1e-3, 10):
            x = [y + rng.uniform(-noise, noise)
                 for y in _solve(*net[:3], 0, 3)]
            low, high, _ = _enclose(net, x, 0, 3)
            self.assertTrue(Fraction(low) <= exact * scale <= Fraction(high))
