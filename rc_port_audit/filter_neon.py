"""rc_port_audit.py - certified floating-point filtered DC reduction."""
from decimal import Decimal
from fractions import Fraction
import math
import random
import unittest
from .reducer import (
    _edges, _node, _number, _port_resistances, _require_connected, reduce_dc)

_DN, _UP = 1.0 - 2.0**-52, 1.0 + 2.0**-51
_DN2, _UP2 = 1.0 - 2.0**-50, 1.0 + 2.0**-50
_TINY, _HUGE = 2.0**-960, 2.0**960


def _enclose(frac):
    try:
        x = float(frac)
    except OverflowError:
        return None
    if not (_TINY <= x <= _HUGE):
        return None
    lo, hi = math.nextafter(x, 0.0), math.nextafter(x, math.inf)
    return (lo, hi) if (_TINY <= lo <= hi <= _HUGE and lo <= frac <= hi) else None


def _build_adj(res_iv, label, up):
    a_mul = _UP if up else _DN
    adj = {x: {} for x in set(label)}
    for u, v, iv in res_iv:
        a, b = label[u], label[v]
        if a == b:
            continue
        if iv is None:
            return None
        g, row = iv[1] if up else iv[0], adj[a]
        prev = row.get(b)
        val = g if prev is None else (prev + g) * a_mul
        if not (_TINY <= val <= _HUGE):
            return None
        row[b] = adj[b][a] = val
    return adj


def _elim(adj, nodes, up):
    s_mul, a_mul, d_mul = (_DN, _UP, _UP2) if up else (_UP, _DN, _DN2)
    rem = set(nodes)
    while rem:
        x = min(rem, key=lambda u: (len(adj[u]), u))
        rem.remove(x)
        star = list(adj.pop(x).items())
        if not star:
            return False
        for a, _ in star:
            del adj[a][x]
        if len(star) == 1:
            continue
        s = star[0][1]
        for _, g in star[1:]:
            s = (s + g) * s_mul
        if not (_TINY <= s <= _HUGE):
            return False
        for i, (a, ga) in enumerate(star):
            row = adj[a]
            for j in range(i + 1, len(star)):
                b, gb = star[j]
                hi_g, lo_g = (ga, gb) if ga >= gb else (gb, ga)
                q = hi_g / s
                if not (_TINY <= q <= _HUGE):
                    return False
                delta = (q * lo_g) * d_mul
                if not (_TINY <= delta <= _HUGE):
                    return False
                prev = row.get(b)
                val = delta if prev is None else (prev + delta) * a_mul
                if not (_TINY <= val <= _HUGE):
                    return False
                row[b] = adj[b][a] = val
    return True


def _check_ports(adj, pts, thresh, up, seen):
    if len(pts) == 2:
        p, q = (pts[0], pts[1]) if pts[0] < pts[1] else (pts[1], pts[0])
        if (p, q) in seen:
            return True
        g = adj[p].get(q)
        if g is None:
            return None
        t_lo, t_hi = thresh[(p, q)]
        if not up:
            if g > t_hi:
                return False
            seen[(p, q)] = g < t_lo
            return True
        if not (g < t_lo):
            return None
        seen[(p, q)] = True
        return True
    m = len(pts)
    k1, k2 = m // 3, (2 * m) // 3
    a, b, c = pts[:k1], pts[k1:k2], pts[k2:]
    for idx, (keep, drop) in enumerate(((a + b, c), (a + c, b), (b + c, a))):
        if len(keep) == 2 and (min(keep), max(keep)) in seen:
            continue
        sub = adj if idx == 2 else {u: dict(nb) for u, nb in adj.items()}
        if not _elim(sub, drop, up):
            return None
        res = _check_ports(sub, keep, thresh, up, seen)
        if res is not True:
            return res
    return True


def _filter_trial(res_iv, label, ports, protected, thresh):
    if thresh is None:
        return None
    adj_lo = _build_adj(res_iv, label, False)
    if adj_lo is None or not _elim(adj_lo, set(adj_lo) - protected, False):
        return None
    seen = {}
    r_lo = _check_ports(adj_lo, ports, thresh, False, seen)
    if r_lo is False:
        return False
    if r_lo is None or not all(seen.values()):
        return None
    adj_hi = _build_adj(res_iv, label, True)
    if adj_hi is None or not _elim(adj_hi, set(adj_hi) - protected, True):
        return None
    return True if _check_ports(adj_hi, ports, thresh, True, {}) is True else None


def reduce_certified(n, resistors, capacitors, ports, budget, *, stats=None):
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
    if stats is not None and not isinstance(stats, dict):
        raise TypeError("stats must be a dict or None")
    label = list(range(n))
    before = _port_resistances(res, label, ports)
    exps = [e[3].numerator.bit_length() - e[3].denominator.bit_length() for e in res]
    shift = (min(exps) + max(exps)) // 2
    scale = Fraction(1 << shift, 1) if shift >= 0 else Fraction(1, 1 << -shift)
    res_iv = [(u, v, _enclose(scale / ohms)) for u, v, _, ohms in res]
    thresh = {k: _enclose(scale / ((1 - limit) * r0)) for k, r0 in before.items()}
    if any(v is None for v in thresh.values()):
        thresh = None
    after, exact_ok, history, acc, rej, fb = before, True, [], 0, 0, 0
    for u, v, _, _ in sorted(res, key=lambda edge: edge[3]):
        a, b = label[u], label[v]
        if a == b or (a in protected and b in protected):
            continue
        keep, drop = (b, a) if b in protected else (a, b)
        trial = [keep if x == drop else x for x in label]
        verdict = _filter_trial(res_iv, trial, ports, protected, thresh)
        if verdict is True:
            acc, label, exact_ok = acc + 1, trial, False
            history.append((u, v))
        elif verdict is False:
            rej += 1
        else:
            fb += 1
            now = _port_resistances(res, trial, ports)
            if all(before[k] - now[k] <= limit * before[k] for k in before):
                label, after, exact_ok = trial, now, True
                history.append((u, v))
    if not exact_ok:
        after = _port_resistances(res, label, ports)
    if stats is not None:
        stats["accepted"], stats["rejected"], stats["fallback"] = acc, rej, fb
    new_id = {p: i for i, p in enumerate(ports)}
    for x in label:
        new_id.setdefault(x, len(new_id))
    mapping = [new_id[x] for x in label]
    def rewire(edges):
        return [(mapping[u], mapping[v], val) for u, v, val, _ in edges
                if mapping[u] != mapping[v]]
    return {"n": len(new_id), "resistors": rewire(res),
            "capacitors": rewire(cap), "ports": [mapping[p] for p in ports],
            "mapping": mapping, "before": dict(before), "after": dict(after),
            "history": history}


class TestReduceCertified(unittest.TestCase):
    def test_differential(self):
        rng, tot_a, tot_r = random.Random(2026), 0, 0
        for _ in range(25):
            n = rng.randint(3, 8)
            ports = rng.sample(range(n), rng.randint(2, min(4, n)))
            res = [(rng.randrange(i), i, rng.choice(
                [1, 0.1, "2.5", Decimal("1e-5"), Fraction(3, 7), 10**6]))
                for i in range(1, n)]
            for _ in range(rng.randint(0, n)):
                u, v = rng.sample(range(n), 2)
                res.append((u, v, rng.choice(
                    [0.01, 5, "1e4", Decimal("3e-3"), Fraction(11, 2), 1e8])))
            caps = [(0, 1, Decimal("1e-12")), (1, 2, 2.5)]
            b = rng.choice([0, 0.05, 0.2, "0.4", Decimal("0.75"), Fraction(1, 3)])
            st = {}
            got = reduce_certified(n, res, caps, ports, b, stats=st)
            exp = reduce_dc(n, res, caps, ports, b)
            self.assertEqual(got, exp)
            self.assertTrue(all(type(v) is Fraction for v in got["after"].values()))
            self.assertEqual(set(st), {"accepted", "rejected", "fallback"})
            self.assertTrue(all(type(v) is int and v >= 0 for v in st.values()))
            tot_a, tot_r = tot_a + st["accepted"], tot_r + st["rejected"]
        self.assertGreater(tot_a, 0)
        self.assertGreater(tot_r, 0)

    def test_exact_boundary(self):
        eps = Fraction(1, 10**30)
        for b in (Fraction(1, 4), Fraction(1, 4) - eps, Fraction(1, 4) + eps):
            st = {}
            got = reduce_certified(3, [(0, 1, 1), (1, 2, 3)], [], [0, 2], b, stats=st)
            self.assertEqual(got, reduce_dc(3, [(0, 1, 1), (1, 2, 3)], [], [0, 2], b))
            self.assertGreaterEqual(st["fallback"], 1)
        st = {}
        got = reduce_certified(3, [(0, 1, 0.1), (1, 2, 0.2)], [], [0, 2], Fraction(1, 3), stats=st)
        self.assertEqual(got, reduce_dc(3, [(0, 1, 0.1), (1, 2, 0.2)], [], [0, 2], Fraction(1, 3)))
        self.assertGreaterEqual(st["fallback"], 1)
        bridge = [(0, 1, 10), (0, 2, 10), (1, 3, 10), (2, 3, 10), (1, 2, 1), (2, 4, 2)]
        st = {}
        got = reduce_certified(5, bridge, [], [0, 3], 0, stats=st)
        self.assertEqual(got, reduce_dc(5, bridge, [], [0, 3], 0))
        self.assertGreaterEqual(st["fallback"], 2)
        self.assertGreaterEqual(st["rejected"], 1)

    def test_extreme_and_ill_conditioned(self):
        for s in ("1e500", "1e-500"):
            r = [(0, 1, Decimal(s)), (1, 2, Decimal(s) * 100)]
            st = {}
            self.assertEqual(reduce_certified(3, r, [], [0, 2], 0.05, stats=st),
                             reduce_dc(3, r, [], [0, 2], 0.05))
            # The remaining edge joins two protected ports and is skipped.
            self.assertEqual(st, {"accepted": 1, "rejected": 0, "fallback": 0})
        for r, b in (([(0, 1, Decimal("1e-350")), (1, 2, Decimal("1e350"))], 0.5),
                     ([(0, 1, 1), (1, 2, 10)], 1 - Fraction(1, 10**350))):
            st = {}
            self.assertEqual(reduce_certified(3, r, [], [0, 2], b, stats=st),
                             reduce_dc(3, r, [], [0, 2], b))
            self.assertGreater(st["fallback"], 0)
        het = [(0, 4, Decimal("1e-12")), (4, 1, 1), (4, 5, Decimal("1e12")),
               (5, 2, 10), (5, 3, 1000), (1, 2, 100)]
        st = {}
        self.assertEqual(reduce_certified(6, het, [], [3, 0, 2, 1], 0.1, stats=st),
                         reduce_dc(6, het, [], [3, 0, 2, 1], 0.1))
        self.assertGreater(st["accepted"] + st["rejected"], 0)

    def test_validation_and_trivial(self):
        st = {}
        self.assertEqual(reduce_certified(2, [(0, 1, 5)], [], [0, 1], 0.5, stats=st),
                         reduce_dc(2, [(0, 1, 5)], [], [0, 1], 0.5))
        self.assertEqual(st, {"accepted": 0, "rejected": 0, "fallback": 0})
        for args in ((1, [], [], [0, 1], 0.1), (True, [(0, 1, 1)], [], [0, 1], 0.1),
                     (3, [(0, 1, 1)], [], [0, 2], 0.1),
                     (2, [(0, 1, 1)], [], [0, 1], float("nan")),
                     (2, [(0, 1, 1)], [], [0, 1], 1)):
            with self.assertRaises(ValueError):
                reduce_certified(*args)
        with self.assertRaises(TypeError):
            reduce_certified(2, [(0, 1, 1)], [], [0, 1], 0.1, stats=123)
