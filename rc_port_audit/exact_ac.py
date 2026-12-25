"""Exact oracle: |Zt(jw)-Zo(jw)| <= tol*|Zo(jw)| for every w in [lo,hi]."""
import re
import unittest
from fractions import Fraction as Q
from math import gcd, lcm

MAX_NODES, MAX_BITS, MAX_STEPS = 12, 2_000_000, 4000

class Limit(Exception):
    """Resource guard; reported as INCONCLUSIVE."""

def exact(v):
    if type(v) not in (int, str, Q):
        raise TypeError("use int, str or Fraction, never float")
    if type(v) is str:
        m = re.search(r"[eE]([-+]?[\d_]+)\s*$", v)
        if len(v) > 4000 or (m and abs(int(m.group(1))) > 4000):
            raise Limit("numeric literal too large")
    return Q(v)

# Polynomials are ascending coefficient lists; [] is zero.
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p

def add(p, r, k=1):
    m = max(len(p), len(r))
    pad = lambda z: list(z) + [0] * (m - len(z))
    return trim(a + k * b for a, b in zip(pad(p), pad(r)))

def mul(p, r):
    out = [0] * max(0, len(p) + len(r) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(r):
            out[i + j] += a * b
    return trim(out)

def val(p, x):
    out = Q(0)
    for c in reversed(p):
        out = out * x + c
    return out

def prim(p):
    """Primitive integer polynomial, scaled by a POSITIVE rational."""
    p = trim(p)
    if not p:
        return []
    m = lcm(*(Q(c).denominator for c in p))
    v = [int(c * m) for c in p]
    if max(c.bit_length() for c in v) > MAX_BITS:
        raise Limit("coefficient size guard")
    g = gcd(*v)
    return [c // g for c in v]

def deriv(p):
    return prim([i * c for i, c in enumerate(p)][1:])

def rem(a, b):
    """Positive multiple of the remainder of a by b."""
    r, m, sg = list(a), abs(b[-1]), 1 if b[-1] > 0 else -1
    while len(r) >= len(b):
        t, k = sg * r[-1], len(r) - len(b)
        r = [m * c for c in r]
        for i, c in enumerate(b):
            r[i + k] -= t * c
        r = prim(r)
    return r

def quo(a, b):
    r, out = [Q(c) for c in a], [Q(0)] * (len(a) - len(b) + 1)
    for k in range(len(out) - 1, -1, -1):
        out[k] = t = r[k + len(b) - 1] / b[-1]
        for i, c in enumerate(b):
            r[i + k] -= t * c
    if any(r):
        raise ArithmeticError("inexact polynomial division")
    return prim(out)

def pgcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return prim(a)

def split(f):
    """(squarefree part, product of factors having odd multiplicity)."""
    c = pgcd(f, deriv(f))
    rad = w = quo(f, c)
    odd, i = [1], 1
    while len(w) > 1:
        y = pgcd(w, c)
        if i % 2:
            odd = mul(odd, quo(w, y))
        w, c, i = y, quo(c, y), i + 1
    return rad, odd

def sturm(p):
    ch = [p, deriv(p)]
    while ch[-1]:
        ch.append([-c for c in rem(ch[-2], ch[-1])])
    return ch[:-1]

def changes(ch, x):
    s = [v > 0 for v in (val(p, x) for p in ch) if v]
    return sum(a != b for a, b in zip(s, s[1:]))

def decide(F, lo, hi):
    """(F(w^2)>=0 on [lo,hi], witness w, equality count; None if identity)."""
    F = prim(F)
    if not F:
        return True, None, None
    at = lambda w: val(F, w * w)
    for w in (lo, hi):
        if at(w) < 0:
            return False, w, None
    if lo == hi:
        return True, None, int(at(lo) == 0)
    rad, odd = split(F)
    ch = sturm(odd)
    def crossings(l, r):  # roots in the open interval
        return changes(ch, l*l) - changes(ch, r*r) - (val(odd, r*r) == 0)
    crossed, queue = crossings(lo, hi) > 0, [(lo, hi)]
    for _ in range(MAX_STEPS):
        if not queue:
            break
        l, r = queue.pop(0)
        if crossings(l, r):
            w = (l + r) / 2
            queue += [(l, w), (w, r)]
        else:  # deg(F)+1 samples: at least one is not a root
            k = len(F) + 1
            w = next(p for p in (l + (r-l)*i/k for i in range(1, k)) if at(p))
        if at(w) < 0:
            return False, w, None
    if crossed:  # violation proven even if the search budget ran out
        return False, None, None
    ch = sturm(rad)
    return True, None, changes(ch, lo*lo) - changes(ch, hi*hi) + (at(lo) == 0)

def network(net):
    """Interpolate N=cofactor_11 and D=det of G+sC from integer s."""
    n, res, cap = net
    if type(n) is not int or n < 1:
        raise ValueError("n must be a positive int")
    if n > MAX_NODES:
        raise Limit("node guard")
    G, C = ([[Q(0)] * n for _ in range(n)] for _ in range(2))
    for items, M, is_r in ((res, G, True), (cap, C, False)):
        for u, v, x in items:
            x = exact(x)
            if not (type(u) is type(v) is int and u != v
                    and 0 <= u <= n and 0 <= v <= n):
                raise ValueError("bad element nodes")
            if x < 0 or (is_r and x == 0):
                raise ValueError("bad element value")
            y = 1 / x if is_r else x
            for i, j, sg in ((u, u, 1), (v, v, 1), (u, v, -1), (v, u, -1)):
                if i and j:
                    M[i-1][j-1] += sg * y
    Ns, Ds = [], []
    for s in range(n + 2):  # one redundant sample checks the degree
        A = [[g + s * c for g, c in zip(x, y)] for x, y in zip(G, C)]
        d = Q(1)
        for k in range(n - 1, -1, -1):  # node 1 is eliminated last
            if A[k][k] <= 0:
                raise ValueError("G is not SPD (no resistive path to ground)")
            if k == 0:
                Ns.append(d)
            d *= A[k][k]
            for i in range(k):
                f = A[i][k] / A[k][k]
                for j in range(k):
                    A[i][j] -= f * A[k][j]
        Ds.append(d)
    out = []
    for y in (Ns, Ds):  # Newton divided differences on 0,1,2,...
        p, basis = [], [Q(1)]
        for k in range(n + 2):
            p, basis = add(p, basis, y[0]), mul(basis, [-k, 1])
            y = [(b - a) / (k + 1) for a, b in zip(y, y[1:])]
        out.append(p)
    if len(out[0]) > n or len(out[1]) > n + 1:
        raise ArithmeticError("interpolation degree check failed")
    return out

def mag2(p):
    """|p(jw)|^2 as a polynomial in x=w^2."""
    e, o = ([c * (-1)**k for k, c in enumerate(p[i::2])] for i in (0, 1))
    return add(mul(e, e), [0] + mul(o, o))

def certify_exact(original, trial, lo, hi, tol):
    try:
        lo, hi, tol = exact(lo), exact(hi), exact(tol)
        if not 0 <= lo <= hi or tol < 0:
            raise ValueError("need 0 <= lo <= hi and tol >= 0")
        (No, Do), (Nt, Dt) = network(original), network(trial)
        P = mul(No, Dt)
        P2, E2 = mag2(P), mag2(add(mul(Nt, Do), P, -1))
        ok, w, eq = decide(add([tol*tol*c for c in P2], E2, -1), lo, hi)
    except Limit as e:
        return {"status": "INCONCLUSIVE", "reason": str(e)}
    err2 = lambda z: val(E2, z * z) / val(P2, z * z)
    out = {"status": "PASS" if ok else "FAIL", "tol_squared": tol * tol,
           "endpoint_errors_squared": (err2(lo), err2(hi))}
    if ok:
        out["equality_points"] = "all" if eq is None else eq
    else:
        out["witness_w"] = w
        out["witness_error_squared"] = None if w is None else err2(w)
    return out

class Tests(unittest.TestCase):
    A, B = ((1, [(1, 0, 1)], [(1, 0, c)]) for c in (100, 400))
    def status(self, want, *args):
        out = certify_exact(*args)
        self.assertEqual(out["status"], want, out)
        return out
    def test_absolute_peak_three_fifths(self):
        (N1, D1), (N2, D2) = network(self.A), network(self.B)
        E2, D = mag2(add(mul(N1, D2), mul(N2, D1), -1)), mag2(mul(D1, D2))
        x = Q(1, 200)**2
        self.assertEqual(val(E2, x) / val(D, x), Q(9, 25))
        gap = add([Q(9, 25) * c for c in D], E2, -1)
        self.assertEqual(prim(gap), mul([1, -40000], [1, -40000]))
    def test_relative_rc(self):  # error = 300w/sqrt(1+(400w)^2)
        o = self.status("PASS", self.A, self.B, 0, "3/1600", "9/20")
        self.assertEqual(o["equality_points"], 1)
        self.status("FAIL", self.A, self.B, 0, Q(3, 1600) + Q(1, 10**30), "9/20")
        o = self.status("FAIL", self.A, self.B, "1/200", "1/200", "3/5")
        self.assertEqual(o["witness_error_squared"], Q(9, 20))
        self.status("PASS", self.A, self.B, 0, 10**12, "3/4")
        self.status("FAIL", self.B, self.A, 0, 1, 1)
        self.status("PASS", self.A, self.A, 0, 1, 0)
    def test_relative_interior_tangency(self):  # peak c/(1+rc+c), w^2=1/(rc)
        o, e = (1, [(1, 0, 1)], [(1, 0, 1)]), Q(1, 10**40)
        for r, peak in ((1, Q(1, 3)), (2, Q(1, 4))):  # second w is irrational
            t = (2, [(1, 0, 1), (1, 2, r)], [(1, 0, 1), (2, 0, 1)])
            self.assertEqual(self.status("PASS", o, t, 0, 3, peak)["equality_points"], 1)
            self.assertEqual(self.status("PASS", o, t, 0, 3, peak + e)["equality_points"], 0)
            f = self.status("FAIL", o, t, 0, 3, peak - e)
            self.assertGreater(f["witness_error_squared"], (peak - e)**2)
            self.status("FAIL", o, t, "1/100", 100, "1/5")  # endpoints pass
    def test_decider(self):
        self.assertFalse(decide([4, -5, 1], Q(1), Q(2))[0])
        self.assertEqual(decide([4, -4, 1], Q(0), Q(5)), (True, None, 1))
        self.assertFalse(decide(mul([-8, 12, -6, 1], [-5, 1]), Q(0), Q(5))[0])
    def test_seven_node_spef_scale(self):
        rs = [Q(r) for r in "12.5 8.75 21.125 3.4 17.9 6.05".split()]
        cs = [Q(c + "e-15") for c in "1.3 0.82 2.15 1.07 0.4 3.3 1.9".split()]
        w, cs2 = 6300000000, [c * Q(101, 100) for c in cs]
        net = lambda q: (7, [(k, k+1, r) for k, r in enumerate(rs, 1)]
                         + [(7, 0, 1000)], [(k, 0, c) for k, c in enumerate(q, 1)])
        def inv(a, b):
            return a / (a*a + b*b), -b / (a*a + b*b)
        def ladder(q):  # continued fraction, no matrix
            y = (Q(1, 1000), w * q[-1])
            for r, c in zip(rs[::-1], q[-2::-1]):
                a, b = inv(*y)
                a, b = inv(a + r, b)
                y = (a, b + w * c)
            return inv(*y)
        (a, b), (c, d) = ladder(cs), ladder(cs2)
        want = ((a-c)**2 + (b-d)**2) / (a*a + b*b)
        o = self.status("PASS", net(cs), net(cs2), 0, w, "1/10")
        self.assertEqual(o["endpoint_errors_squared"][1], want)
        self.status("FAIL", net(cs), net(cs2), 0, w, "1e-6")
    def test_input_and_guard(self):
        self.assertRaises(TypeError, certify_exact, self.A, self.B, 0, 1, 0.1)
        self.assertRaises(ValueError, network, (2, [(1, 0, 1)], [(2, 0, 1)]))
        self.status("INCONCLUSIVE", (13, [], []), self.A, 0, 1, 1)

if __name__ == "__main__":
    unittest.main()
