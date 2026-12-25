"""AC-only grounded TICER reduction for RC port networks (separate from the DC API).

Network: (n, res, caps); res = (u, v, R) items, caps = (node, 0, C) or (0, node, C).
Node 0 is ground, node 1 is the drive. Acceptance rests solely on `check`.
"""
import heapq
import re
import math
import unittest
from fractions import Fraction

STATUSES = ("PASS", "FAIL", "INCONCLUSIVE")

def _positive(x):
    if type(x) not in (int, Fraction, str):  # also rejects bool and float
        raise TypeError(f"value must be int, Fraction or decimal string: {x!r}")
    if isinstance(x, str):
        exponent = re.search(r"[eE]([-+]?[\d_]+)\s*$", x)
        if len(x)>4000 or (exponent and abs(int(exponent[1]))>4000):
            raise ValueError("numeric literal too large")
    x = Fraction(x)
    if x <= 0:
        raise ValueError("R and C values must be positive")
    return x

def _node(v, low, n):
    if type(v) is not int or not low <= v <= n:
        raise ValueError(f"invalid node {v!r}")
    return v

def _join(adj, u, v, r):
    old = adj[u].get(v)
    if old is not None:
        r = old * r / (old + r)
    adj[u][v] = adj[v][u] = r

def _parse(a):
    n, res, caps = a
    _node(n, 1, math.inf)
    res = tuple((_node(u, 0, n), _node(v, 0, n), _positive(r)) for u, v, r in res)
    if len(res) < n: raise ValueError("too few resistors for connectivity")
    def grounded(u, v, x):
        _node(u, 0, n)
        _node(v, 0, n)
        if (u == 0) == (v == 0):
            raise ValueError("expected a grounded capacitor")
        return (u or v, 0, _positive(x))
    caps = tuple(grounded(*edge) for edge in caps)
    adj, cap = [{} for _ in range(n + 1)], [Fraction(0)] * (n + 1)
    for u, v, r in res:
        if u == v:
            raise ValueError("self-loop resistor")
        _join(adj, u, v, r)
    for v, _, c in caps:
        cap[v] += c
    seen, stack = {0}, [0]
    while stack:
        for v in adj[stack.pop()]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    if len(seen) != n + 1:
        raise ValueError("network is not resistively connected to ground")
    if len(adj[0]) != 1:
        raise ValueError("exactly one node may carry the grounded load")
    return (n, res, caps), adj, cap

def _tau(c, resistances):
    return c / sum(1 / r for r in resistances)

def _eliminate(adj, cap, protected, grid, limit):
    """Remove up to `limit` internal nodes of degree <= 2, smallest tau first."""
    adj, cap = [dict(d) for d in adj], list(cap)
    version, heap, done = [0] * len(adj), [], 0

    def push(v):
        version[v] += 1
        if v not in protected and len(adj[v]) <= 2:
            heapq.heappush(heap, (_tau(cap[v], adj[v].values()), v, version[v]))

    for v in range(1, len(adj)):
        push(v)
    while heap and done < limit:
        _, x, ver = heapq.heappop(heap)
        if ver != version[x]:
            continue
        nbrs, c = sorted(adj[x].items()), cap[x]
        for u, _ in nbrs:
            del adj[u][x]
        u, r1 = nbrs[0]
        if len(nbrs) == 1:
            cap[u] += c
        else:  # TICER split, floored to a dyadic grid; total C is conserved exactly
            v, r2 = nbrs[1]
            share = Fraction(c * r2 * grid // (r1 + r2), grid)
            cap[u] += share
            cap[v] += c - share
            _join(adj, u, v, r1 + r2)
        adj[x], version[x], done = None, -1, done + 1
        for u, _ in nbrs:
            push(u)
    return adj, cap, done

def _build(adj, cap):
    keep = [v for v in range(1, len(adj)) if adj[v] is not None]
    index = {0: 0, **{v: i for i, v in enumerate(keep, 1)}}  # drive stays node 1
    res = tuple((index[u], index[v], r) for u in keep for v, r in adj[u].items() if v < u)
    return (len(keep), res, tuple((index[v], 0, cap[v]) for v in keep if cap[v])), index

def _schedule(k, m):
    if k <= m:
        return list(range(k, 0, -1))
    if m == 1:
        return [k]
    # Distinct prefixes, including one elimination as the final attempt.
    return [k - (k - 1) * j // (m - 1) for j in range(m)]

def reduce_ticer(a, ports, check, *, max_attempts=12):
    if not callable(check):
        raise TypeError("check must be callable")
    if type(max_attempts) is not int or max_attempts < 1:
        raise ValueError("max_attempts must be a positive int")
    original, adj, cap = _parse(a)
    n, ports = original[0], list(ports)
    if len({_node(p, 1, n) for p in ports}) != len(ports):
        raise ValueError("ports must be distinct")
    protected = {0, 1, *adj[0], *ports}  # ground, drive, load, supplied ports
    smallest = min((c for c in cap if c), default=Fraction(1))
    grid = 1 << max(48, math.ceil(n * 2**40 / smallest).bit_length())
    full = _eliminate(adj, cap, protected, grid, n)
    most, attempts = full[2], []
    for k in _schedule(most, max_attempts):
        step = full if k == most else _eliminate(adj, cap, protected, grid, k)
        trial, index = _build(*step[:2])
        result = check(original, trial)
        if not isinstance(result, dict) or result.get("status") not in STATUSES:
            raise ValueError("check must return a dict with a valid status")
        attempts.append({"eliminated": k, "nodes": trial[0], "status": result["status"]})
        if result["status"] == "PASS":
            return {"net": trial, "ports": [index[p] for p in ports], "attempts": attempts,
                    "status": "PASS", "certificate": dict(result)}
    reason = "no attempted reduction passed" if attempts else "no eligible internal node"
    return {"net": original, "ports": ports, "attempts": attempts,
            "status": "IDENTITY_FALLBACK", "certificate": {"kind": "identity", "reason": reason}}

class ReduceTicerTests(unittest.TestCase):  # stub checks: structure only, not AC accuracy
    @staticmethod
    def chain(n):
        res = [(i, i + 1, "1") for i in range(1, n)] + [(n, 0, 1000)]
        return n, res, [(i, 0, "0.001") for i in range(1, n + 1)]

    def test_long_chain(self):
        out = reduce_ticer(self.chain(10000), [10000, 1], lambda a, b: {"status": "PASS"})
        n, res, caps = out["net"]
        self.assertEqual((n, out["ports"], out["status"]), (2, [2, 1], "PASS"))
        self.assertEqual(sorted(res), [(2, 0, 1000), (2, 1, 9999)])
        self.assertEqual(sum(c for _, _, c in caps), 10)
        self.assertLess(max(c.denominator.bit_length() for _, _, c in caps), 128)

    def test_backoff_and_identity(self):
        replies = iter(["FAIL", "INCONCLUSIVE", "PASS"])
        out = reduce_ticer(self.chain(6), [1, 6], lambda a, b: {"status": next(replies)})
        self.assertEqual((out["net"][0], len(out["attempts"])), (4, 3))
        out = reduce_ticer(self.chain(6), [6], lambda a, b: {"status": "INCONCLUSIVE"})
        self.assertEqual((out["status"], out["net"][0]), ("IDENTITY_FALLBACK", 6))

    def test_rejects_inexact(self):
        for bad in (1.0, True):
            with self.assertRaises(TypeError):
                reduce_ticer((1, [(1, 0, bad)], []), [1], lambda a, b: {"status": "PASS"})

if __name__ == "__main__":
    unittest.main()
