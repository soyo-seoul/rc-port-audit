"""ac_bound.py: rigorous O(n) AC driving-point bound for grounded RC trees.
Assumptions: net=(n,res,caps), nodes 1..n, ground 0, drive 1; exact positive
int/Fraction/Decimal/decimal-str (no float/bool); undirected parallel R; caps
to ground only; connected to ground; 1 grounded load tree (else INCONCLUSIVE).
"""
from collections import deque
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from math import isqrt
import unittest

def _exact(x, zero_ok=False):
    if isinstance(x, (bool, float)): raise ValueError("float/bool rejected")
    if isinstance(x, (int, Fraction)): v = Fraction(x)
    elif isinstance(x, (str, Decimal)):
        try: d = Decimal(x.strip()) if isinstance(x, str) else x
        except InvalidOperation as e: raise ValueError("bad decimal") from e
        if not d.is_finite(): raise ValueError("non-finite")
        if abs(d.as_tuple().exponent)>4000: raise ValueError("exponent too large")
        v = Fraction(d)
    else: raise ValueError("unsupported type")
    if v < 0 or (not zero_ok and v == 0): raise ValueError("out of range")
    return v

def _node(x, lo, hi=None):
    if isinstance(x, bool) or not isinstance(x, int) or x < lo or (hi is not None and x > hi): raise ValueError("bad node")
    return x

def _parse_tree(net):
    if not isinstance(net, (tuple, list)) or len(net) != 3: raise ValueError("bad net")
    n, res, caps = net
    n = _node(n, 1)
    cond = {}
    for u, v, r in res:
        u, v, r = _node(u, 0, n), _node(v, 0, n), _exact(r)
        if u == v: raise ValueError("self-loop")
        k = (u, v) if u < v else (v, u)
        cond[k] = cond.get(k, Fraction(0)) + Fraction(1) / r
    if len(cond) < n: raise ValueError("too few resistors for connectivity")
    cap = [Fraction(0)] * (n + 1)
    for it in caps:
        if len(it) == 2: u, c = _node(it[0], 1, n), _exact(it[1])
        elif len(it) == 3:
            u, v, c = _node(it[0], 0, n), _node(it[1], 0, n), _exact(it[2])
            if (u == 0) == (v == 0): raise ValueError("caps to ground only")
            u = v if u == 0 else u
        else: raise ValueError("bad cap")
        cap[u] += c
    adj = [[] for _ in range(n + 1)]
    for (u, v), g in cond.items():
        r = Fraction(1) / g
        adj[u].append((v, r)); adj[v].append((u, r))
    par, rpar, order, q = [-1] * (n + 1), [Fraction(0)] * (n + 1), [0], deque([0])
    par[0] = 0
    while q:
        u = q.popleft()
        for v, r in adj[u]:
            if par[v] == -1:
                par[v], rpar[v] = u, r
                order.append(v); q.append(v)
    if len(order) != n + 1: raise ValueError("disconnected from ground")
    return None if (len(cond) != n or len(adj[0]) != 1) else (n, par, rpar, order, cap)

def _moments(tree):
    n, par, rpar, order, cap = tree
    rev, fwd = order[:0:-1], order[1:]
    def solve(rhs):
        cur = list(rhs)
        for u in rev:
            if par[u]: cur[par[u]] += cur[u]
        vol = [Fraction(0)] * (n + 1)
        for u in fwd: vol[u] = vol[par[u]] + cur[u] * rpar[u]
        return vol
    e1 = [Fraction(0)] * (n + 1); e1[1] = Fraction(1)
    v0 = solve(e1)
    c0 = [cap[i] * v0[i] for i in range(n + 1)]
    v1 = solve(c0)
    c1 = [cap[i] * v1[i] for i in range(n + 1)]
    v2 = solve(c1)
    dot = lambda x, y: sum((x[i] * y[i] for i in range(1, n + 1)), Fraction(0))
    return v0[1], dot(c0, v0), dot(c0, v1), dot(c1, v1), dot(c1, v2), dot(cap, [x * x for x in v2])

def _ceil_sqrt(x):
    if x <= 0: return Fraction(0)
    p, q = x.numerator, x.denominator
    k = 1 << max(0, (q.bit_length() - p.bit_length()) // 2 + 24)
    n = (p * k * k + q - 1) // q
    m = isqrt(n)
    return Fraction(m + (m * m < n), k)

def certify_large(a, b, hi, tol):
    hi, tol = _exact(hi, True), _exact(tol, True)
    ta, tb = _parse_tree(a), _parse_tree(b)
    if ta is None or tb is None:
        return {"status": "INCONCLUSIVE", "reason": "meshed or multi-ground unsupported", "upper": None}
    if ta[:3] == tb[:3] and ta[4] == tb[4]:
        return {"status":"PASS", "reason":"identical trees", "upper":Fraction(0)}
    ma, mb = _moments(ta), _moments(tb)
    d = [mb[k] - ma[k] for k in range(6)]
    h2 = hi * hi
    h3, h4, h5 = h2 * hi, h2 * h2, h2 * h2 * hi
    r_lo = ma[0] * ma[0] / (ma[0] + h2 * ma[2])
    i_lo = (hi * ma[1] * ma[1] / (ma[1] + h2 * ma[3])) if ma[1] else Fraction(0)
    re_l4, re_u4 = d[0] - h2 * d[2] - h4 * ma[4], d[0] - h2 * d[2] + h4 * mb[4]
    im_l3, im_u3 = -hi * d[1] - h3 * ma[3], -hi * d[1] + h3 * mb[3]
    g_l5, g_u5 = -d[1] + h2 * d[3] - h4 * mb[5], -d[1] + h2 * d[3] + h4 * ma[5]
    re_l = max(-ma[0], d[0] - h2 * mb[2], min(d[0], re_l4))
    re_u = min(mb[0], d[0] + h2 * ma[2], max(d[0], re_u4))
    im_l = max(-hi * mb[1], min(0, im_l3), min(0, hi * min(-d[1], g_l5)))
    im_u = min(hi * ma[1], max(0, im_u3), max(0, hi * max(-d[1], g_u5)))
    b_re, b_im = max(abs(re_l), abs(re_u)), max(abs(im_l), abs(im_u))
    q_up = (b_re * b_re + b_im * b_im) / (r_lo * r_lo + i_lo * i_lo)
    upper = (b_re / r_lo) if (b_im == 0 and i_lo == 0) else _ceil_sqrt(q_up)
    if q_up <= tol * tol:
        return {"status": "PASS", "reason": "certified on [0, hi]", "upper": min(upper, tol)}
    if abs(d[0]) > tol * ma[0]:
        return {"status": "FAIL", "reason": "DC mismatch exceeds tol", "upper": upper}
    re_hl, re_hu = max(-ma[0], d[0] - h2 * mb[2], re_l4), min(mb[0], d[0] + h2 * ma[2], re_u4)
    im_hl, im_hu = max(-hi * mb[1], im_l3, hi * g_l5), min(hi * ma[1], im_u3, hi * g_u5)
    n_lo = max(0, re_hl, -re_hu) ** 2 + max(0, im_hl, -im_hu) ** 2
    r_hi = min(ma[0], ma[0] - h2 * ma[2] + h4 * ma[4])
    i_hi = min(hi * ma[1], hi * ma[1] - h3 * ma[3] + h5 * ma[5])
    if n_lo > tol * tol * min(ma[0] * ma[0], r_hi * r_hi + i_hi * i_hi):
        return {"status": "FAIL", "reason": "proven mismatch at hi", "upper": upper}
    return {"status": "INCONCLUSIVE", "reason": "bound exceeds tol", "upper": upper}

class _Tests(unittest.TestCase):
    def test_analytic_and_cancellation(self):
        a = (1, [(1, 0, "2"), (0, 1, 2)], [(1, "1")])
        b_ok = (1, [(1, 0, 1)], [(1, 0, Fraction(101, 100))])
        r = certify_large(a, b_ok, "0.1", "0.002")
        self.assertEqual(r["status"], "PASS")
        self.assertTrue(isinstance(r["upper"], Fraction) and Fraction(9, 10000) < r["upper"] <= Fraction(2, 1000))
        self.assertEqual(certify_large(a, (1, [(1, 0, 1)], [(1, 2)]), "0.1", "0.05")["status"], "FAIL")
        r_dc = certify_large(a, (1, [(1, 0, "1.1")], [(1, 1)]), 0, "0.05")
        self.assertEqual((r_dc["status"], r_dc["upper"]), ("FAIL", Fraction(1, 10)))
        self.assertEqual(certify_large(a, b_ok, 10, "0.05")["status"], "INCONCLUSIVE")
    def test_large_tree_meshed_and_errors(self):
        n = 2000; caps = [(i, "1e-12") for i in range(1, n + 1)]
        ra = [(i, i + 1, "0.01") for i in range(1, n)] + [(n, 0, 1000)]
        rb = [(i, i + 1, "0.01") for i in range(1, n)] + [(n, 0, 1001)]
        r = certify_large((n, ra, caps), (n, rb, caps), "1000", "0.01")
        self.assertEqual(r["status"], "PASS")
        self.assertLessEqual(r["upper"], Fraction(1, 100))
        t = (2, [(1, 2, 10), (2, 0, 10)], [(1, "1e-9")])
        m = (2, [(1, 2, 10), (2, 0, 10), (1, 0, 10)], [(1, "1e-9")])
        rm = certify_large(t, m, "1e5", "0.1")
        self.assertEqual((rm["status"], rm["upper"]), ("INCONCLUSIVE", None))
        for bad in [(1, [(1, 0, 1.0)], []), (1, [(1, 0, True)], []), (2, [(1, 0, 1)], []),
                    (2, [(1, 2, 1), (2, 0, 1)], [(1, 2, 1)]), (1, [(1, 0, 1)], [(1, 0)])]:
            with self.assertRaises(ValueError): certify_large(bad, t, 1, "0.1")
        with self.assertRaises(ValueError): certify_large(t, t, 1.0, "0.1")

if __name__ == "__main__": unittest.main()
