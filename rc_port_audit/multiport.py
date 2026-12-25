"""multiport.py: exact continuous-band multiport RC impedance comparison."""
import unittest
from fractions import Fraction as F
from itertools import zip_longest
from ._ac_math import QC, _rat, assemble

def _dot(row, v): return sum((x * y for x, y in zip(row, v)), QC(0))
def _energy(X, v): return sum((_dot(row, v).norm2() for row in X), F(0))

def _port_z(G, C, ports, w):
    """Return (|det(G+jwC)|^2, port impedance matrix), or None if singular."""
    n, mag = len(G), F(1)
    A = [[QC(G[r][c], w * C[r][c]) for c in range(n)]
         + [QC(int(r == q - 1)) for q in ports] for r in range(n)]
    for c in range(n):
        k = next((r for r in range(c, n) if A[r][c].norm2()), None)
        if k is None:
            return None
        A[c], A[k] = A[k], A[c]
        p = A[c][c]
        mag *= p.norm2()
        A[c] = [x / p for x in A[c]]
        for r in range(n):
            if r != c and A[r][c].norm2():
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return mag, [A[q - 1][n:] for q in ports]

def _sample(nets, w):
    sa, sb = (_port_z(*net, w) for net in nets)
    if sa is None or sb is None:
        return None
    D = [[y - x for x, y in zip(ra, rb)] for ra, rb in zip(sa[1], sb[1])]
    return sa[0] * sb[0], sa[1], D

def _gram(Z, D, t2):
    """M = t2 Z^H Z - D^H D."""
    def g(X, i, j):
        return sum((QC(r[i].r, -r[i].i) * r[j] for r in X), QC(0))
    p = range(len(Z))
    return [[g(Z, i, j).scale(t2) - g(D, i, j) for j in p] for i in p]

def _neg_dir(M):
    """Rational complex v with v^H M v < 0, or None iff Hermitian M is PSD."""
    n = len(M)
    for k in range(n):
        if M[k][k].r < 0:
            return [QC(int(i == k)) for i in range(n)]
    for k in range(n):
        for j in range(n):
            b = M[k][j]
            if M[k][k].r == 0 and b.norm2():
                v = [QC(int(i == j)) for i in range(n)]
                v[k] = b.scale(-(M[j][j].r + 1) / (2 * b.norm2()))
                return v
    k = next((i for i in range(n) if M[i][i].r > 0), None)
    if k is None:
        return None
    rest = [i for i in range(n) if i != k]
    u = _neg_dir([[M[i][j] - M[i][k] * M[k][j] / M[k][k] for j in rest] for i in rest])
    if u is None:
        return None
    return u[:k] + [QC(0) - _dot([M[k][j] for j in rest], u) / M[k][k]] + u[k:]

def _elementary(M):
    """Elementary symmetric functions of eigenvalues (Faddeev-LeVerrier)."""
    p = range(len(M))
    B, out = [[QC(int(i == j)) for j in p] for i in p], []
    for k in range(1, len(M) + 1):
        B = [[_dot(M[i], [B[r][j] for r in p]) for j in p] for i in p]
        c = -sum((B[i][i].r for i in p), F(0)) / k
        out.append(c if k % 2 == 0 else -c)
        for i in p:
            B[i][i] = B[i][i] + QC(c)
    return out

# Real polynomials: Fraction coefficients, low degree first; [] is zero.
def _trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p
def _sub(a, b): return _trim(x - y for x, y in zip_longest(a, b, fillvalue=F(0)))
def _mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out
def _divmod(a, b):
    r = _trim(a)
    q = [F(0)] * max(0, len(r) - len(b) + 1)
    while len(r) >= len(b):
        s, f = len(r) - len(b), r[-1] / b[-1]
        q[s] = f
        r = _trim(x - f * b[i - s] if i >= s else x for i, x in enumerate(r))
    return q, r
def _monic(p): return [x / p[-1] for x in p]
def _der(p): return _trim([i * x for i, x in enumerate(p)][1:])
def _gcd(a, b):
    while b:
        a, b = b, _monic(_divmod(a, b)[1])
    return _monic(a)
def _ev(p, x):
    y = F(0)
    for c in reversed(p):
        y = y * x + c
    return y

def _odd_part(p):
    """Monic product of the odd-multiplicity square-free factors (Yun)."""
    f = _monic(p)
    g, out, odd = _gcd(f, _der(f)), [F(1)], True
    b, c = _divmod(f, g)[0], _divmod(_der(f), g)[0]
    while len(b) > 1:
        d = _sub(c, _der(b))
        a = _gcd(b, d)
        if odd:
            out = _mul(out, a)
        b, c, odd = _divmod(b, a)[0], _divmod(d, a)[0], not odd
    return out

def _goes_negative(p, a, b):
    """Decide exactly whether p < 0 somewhere in the open interval (a, b)."""
    if not p:
        return False
    # For x in [a,b] with a>=0, bound each monomial from below.
    if a >= 0 and sum(c * (a if c >= 0 else b)**j for j,c in enumerate(p)) >= 0:
        return False
    o = _odd_part(p)
    chain = [o, _der(o)]
    while chain[-1]:
        r = _divmod(chain[-2], chain[-1])[1]
        chain.append([-x / abs(r[-1]) for x in r])
    def var(x):
        s = [v for v in (_ev(q, x) for q in chain) if v]
        return sum(u * v < 0 for u, v in zip(s, s[1:]))
    roots = var(a) - var(b) - (_ev(o, b) == 0)
    return roots > 0 or p[-1] * _ev(o, (a + b) / 2) < 0

def _interp(xs, ys):
    c, p = list(ys), []
    for j in range(1, len(xs)):
        for i in range(len(xs) - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
    for x, y in zip(reversed(xs), reversed(c)):
        p = _sub(_mul(p, [-x, F(1)]), [-y])
    return p

def _scaled(nets, t2, w):
    s, Z, D = _sample(nets, w)
    return [e * s ** (k + 1) for k, e in enumerate(_elementary(_gram(Z, D, t2)))]

def _polys(nets, t2):
    d = len(nets[0][2]) * (len(nets[0][0]) + len(nets[1][0]) - 1)
    ws = [F(k) for k in range(d + 1)]
    return [_interp([w * w for w in ws], ys)
            for ys in zip(*(_scaled(nets, t2, w) for w in ws))]

def _net(net, ports):
    if not isinstance(net, (tuple, list)) or len(net) != 3:
        raise ValueError("network must be (n, resistors, capacitors)")
    G, C = assemble(*net)
    if (not isinstance(ports, (tuple, list)) or not ports
            or any(type(q) is not int or not 1 <= q <= len(G) for q in ports)
            or len(set(ports)) != len(ports)):
        raise ValueError("ports must be distinct non-ground node ints")
    return G, C, tuple(ports)

def certify_multi(a, b, ports_a, ports_b, lo, hi, tol, max_splits=64):
    """Test ||(Zb-Za)i||_2 <= tol ||Za i||_2 for every complex current i.
    Requires resistor paths to ground. Splits only locate a witness after
    the exact sign test has already established a violation.
    """
    nets = (_net(a, ports_a), _net(b, ports_b))
    lo, hi, tol = _rat(lo), _rat(hi), _rat(tol)
    if len(ports_a) != len(ports_b) or lo < 0 or hi < lo or tol < 0:
        raise ValueError("need equal port counts, 0 <= lo <= hi, tol >= 0")
    if type(max_splits) is not int or max_splits < 0:
        raise ValueError("max_splits must be a nonnegative int")
    t2 = tol * tol
    info = {"splits": 0, "probes": 0, "degrees_in_w2": None, "violation_proved": False}
    def done(status, reason, witness=None):
        return dict(info, status=status, reason=reason, witness=witness)
    def probe(w):
        info["probes"] += 1
        _, Z, D = _sample(nets, w)
        v = _neg_dir(_gram(Z, D, t2))
        if v is None:
            return None
        err, allowed = _energy(D, v), t2 * _energy(Z, v)
        if err <= allowed:
            raise ArithmeticError("internal witness check failed")
        info["violation_proved"] = True
        return {"omega": w, "current": [(x.r, x.i) for x in v],
                "error_sq": err, "allowed_sq": allowed}
    if _sample(nets, F(0)) is None:
        return done("INCONCLUSIVE", "singular_conductance")
    for w in sorted({lo, hi}):
        hit = probe(w)
        if hit:
            return done("FAIL", "witness", hit)
    if lo == hi:
        return done("PASS", "exact_point")
    polys = _polys(nets, t2)
    info["degrees_in_w2"] = [len(p) - 1 for p in polys]  # -1 means zero
    bad = next((p for p in polys if _goes_negative(p, lo * lo, hi * hi)), None)
    if bad is None:
        return done("PASS", "exact_band")
    info["violation_proved"] = True
    while info["splits"] < max_splits:
        info["splits"] += 1
        mid = (lo + hi) / 2
        hit = probe(mid)
        if hit:
            return done("FAIL", "witness", hit)
        if _goes_negative(bad, lo * lo, mid * mid):
            hi = mid
        else:
            lo = mid
    return dict(done("FAIL", "proved_no_witness"), bracket=(lo,hi))

class Tests(unittest.TestCase):
    # Differential-mode relative error is s/(1+s)^2: peak exactly 1/2 at w=1.
    A = (3, [(1, 0, 1), (2, 0, 1), (1, 3, 2)], [(1, 0, 1), (2, 0, 1), (3, 2, "1/2")])
    B = (2, [(1, 0, 1), (2, 0, 1)], [(1, 0, 1), (2, 0, 1)])
    P = (3, [(1, 0, 2), (1, 2, 3), (2, 3, 1), (3, 0, 5)],
         [(1, 0, 1), (2, 3, "1/2"), (3, 0, 2)])
    Q = (3, [(1, 0, 2), (1, 2, 3), (2, 3, "11/10"), (3, 0, 5)],
         [(1, 0, 1), (2, 3, "2/3"), (3, 0, 2)])

    def run_ab(self, tol, ports=(1, 2), hi=7, **kw):
        return certify_multi(self.A, self.B, ports, ports, 0, hi, tol, **kw)

    def test_interior_and_endpoint_ties(self):
        self.assertEqual(self.run_ab("1/2")["status"], "PASS")
        self.assertEqual(self.run_ab("1/2", hi=1)["status"], "PASS")

    def test_narrow_violation_and_budget(self):
        r = self.run_ab("4999/10000")
        self.assertEqual(r["status"], "FAIL")
        self.assertGreater(r["witness"]["error_sq"], r["witness"]["allowed_sq"])
        r = self.run_ab("4999/10000", max_splits=2)
        self.assertEqual((r["status"], r["reason"]), ("FAIL", "proved_no_witness"))
        self.assertTrue(r["violation_proved"])

    def test_single_ports_miss_coupling(self):
        for q in (1, 2):
            self.assertEqual(self.run_ab("1/5", (q,))["status"], "PASS")
        self.assertEqual(self.run_ab("1/5")["status"], "FAIL")

    def test_pure_off_diagonal(self):
        a = (2, [(1, 0, 3), (2, 0, 3), (1, 2, 3)], [])  # Z = [[2,1],[1,2]]
        b = (2, [(1, 0, 2), (2, 0, 2)], [])             # Z = diag(2,2)
        for ports, tol, want in (((1,), 0, "PASS"), ((2,), 0, "PASS"),
                                 ((1, 2), "99/100", "FAIL"), ((1, 2), 1, "PASS")):
            self.assertEqual(certify_multi(a, b, ports, ports, 0, 1, tol)["status"], want)

    def test_identity_and_port_order(self):
        for pb, want in (((1, 3), "PASS"), ((3, 1), "FAIL")):
            r = certify_multi(self.P, self.P, (1, 3), pb, 0, 2, 0)
            self.assertEqual(r["status"], want)

    def test_polynomials_off_nodes_and_grid(self):
        nets, t2 = (_net(self.P, (1, 3)), _net(self.Q, (1, 3))), F(1, 400)
        polys = _polys(nets, t2)
        for w in (F(7, 3), F(23, 2)):
            self.assertEqual([_ev(p, w * w) for p in polys], _scaled(nets, t2, w))
        for tol in (F(1, 1000), F(1, 20), F(1)):
            r = certify_multi(self.P, self.Q, (1, 3), (1, 3), 0, 3, tol)
            self.assertIn(r["status"], ("PASS", "FAIL"))
            if r["status"] == "PASS":
                for k in range(13):
                    _, Z, D = _sample(nets, F(k, 4))
                    self.assertIsNone(_neg_dir(_gram(Z, D, tol * tol)))

    def test_sign_decision(self):
        sq, cube = [F(1), F(-2), F(1)], [F(-1), F(3), F(-3), F(1)]
        self.assertFalse(_goes_negative(sq, F(0), F(2)))
        self.assertTrue(_goes_negative([-x for x in sq], F(0), F(2)))
        self.assertTrue(_goes_negative(cube, F(0), F(1)))
        self.assertFalse(_goes_negative(cube, F(1), F(2)))

    def test_invalid_and_singular(self):
        good = dict(a=self.A, b=self.B, ports_a=(1, 2), ports_b=(1, 2), lo=0, hi=1, tol=1)
        for change in (dict(tol=0.5), dict(tol=-1), dict(lo=2), dict(lo=-1),
                       dict(ports_a=(1,)), dict(ports_a=(1, 1)), dict(ports_a=(0, 1)),
                       dict(ports_b=(1, 3)), dict(ports_a=(True, 2)), dict(ports_a=()),
                       dict(max_splits=-1), dict(a=(1, []))):
            with self.subTest(change=change), self.assertRaises(ValueError):
                certify_multi(**dict(good, **change))
        floating = (2, [(1, 0, 1)], [(1, 2, 1)])
        r = certify_multi(floating, self.B, (1, 2), (1, 2), 1, 2, 1)
        self.assertEqual((r["status"], r["reason"]), ("INCONCLUSIVE", "singular_conductance"))

if __name__ == "__main__":
    unittest.main()
