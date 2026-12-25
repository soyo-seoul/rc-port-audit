"""Frequency-uniform certificate for ||(Zb-Za)i||_2 <= tol ||Za i||_2 on RC trees."""
import random
from fractions import Fraction
from math import isqrt
from operator import mul
K = 256                       # fixed-point fractional bits; all rounding is outward
ONE = 1 << K
def up(a): return -(-a >> K)
def cdiv(a, b): return -(-a // b)
class I:                      # interval [l,h] / 2**K
    __slots__ = ("l", "h")
    def __init__(s, l, h): s.l, s.h = l, h
    def __add__(s, o): return I(s.l + o.l, s.h + o.h)
    def __sub__(s, o): return I(s.l - o.h, s.h - o.l)
    def __mul__(s, o):
        if s.l >= 0 and o.l >= 0: return I(s.l * o.l >> K, up(s.h * o.h))
        q = (s.l * o.l, s.l * o.h, s.h * o.l, s.h * o.h)
        return I(min(q) >> K, up(max(q)))
    def __truediv__(s, o):
        if o.l <= 0: raise ZeroDivisionError("interval divisor not positive")
        return I((s.l << K) // (o.h if s.l >= 0 else o.l),
                 cdiv(s.h << K, o.l if s.h >= 0 else o.h))
    def mag(s): return max(-s.l, s.h)
Z, U = I(0, 0), I(ONE, ONE)
def iv(x): return I((x.numerator << K) // x.denominator, cdiv(x.numerator << K, x.denominator))
def need(c, msg):
    if not c: raise ValueError(msg)
def add(row, c, other):       # row += c*other, sparse
    for k, x in other.items():
        row[k] = row[k] + c * x if k in row else c * x
class Net:
    def __init__(s, net, ports):
        n, res, caps = net
        num = lambda x: type(x) in (int, Fraction) and x > 0
        node = lambda x: type(x) is int and 0 <= x <= n
        need(type(n) is int and n > 0 and len(res) == n, "bad node/resistor count")
        need(ports and all(node(x) and x for x in ports) and len(set(ports)) == len(ports), "bad ports")
        adj, cap = [[] for _ in range(n + 1)], [Z] * (n + 1)
        for u, v, r in res:
            need(node(u) and node(v) and u != v and num(r), "bad resistor")
            adj[u].append((v, r)); adj[v].append((u, r))
        for u, v, c in caps:
            need(node(u) and node(v) and (u == 0) != (v == 0) and num(c), "bad capacitor")
            cap[u or v] = cap[u or v] + iv(c)
        need(len(adj[0]) == 1, "need exactly one load to ground")
        par, dep, g, order = [-1] * (n + 1), [Z] * (n + 1), [Z] * (n + 1), [0]
        par[0] = 0
        for u in order:
            for v, r in adj[u]:
                if par[v] < 0:
                    par[v] = u; x = iv(r); dep[v] = dep[u] + x; g[v] = U / x; order.append(v)
        need(len(order) == n + 1, "resistors are not a spanning tree")
        s.n, s.par, s.order, s.m = n, par, order[1:], len(ports)
        idx = s.idx = {v: k for k, v in enumerate(ports)}
        s.cap, s.g = [c.h for c in cap], [x.h for x in g]
        s.a, s.d, S = [0] * (n + 1), [0] * (n + 1), [0] * (n + 1)
        cnt, lump = [0] * (n + 1), cap[:]
        for v in reversed(s.order):
            t = g[v].l
            if v not in idx:
                d = t + S[v]
                if d <= 0: raise ZeroDivisionError("scale outside fixed-point range")
                s.a[v] = cdiv(g[v].h << K, g[v].h + S[v]); s.d[v] = cdiv(1 << 2 * K, d)
                t = t * S[v] // d
            S[par[v]] += t
            if v in idx or cnt[v]: cnt[par[v]] += 1
            else: lump[par[v]] = lump[par[v]] + lump[v]
        s.skeleton(ports, dep, lump, [v for v in s.order if v in idx or cnt[v] > 1])
    def skeleton(s, ports, dep, lump, keys):
        idx, ks = s.idx, set(keys)
        top, G, b1, b0 = {}, {}, {}, {}
        m1, m0 = {u: Z for u in [0] + keys}, {u: Z for u in [0] + keys}
        for u in keys:
            path, w = [], s.par[u]
            while w and w not in ks: path.append(w); w = s.par[w]
            L = dep[u] - dep[w]; A = B = D = Z
            for v in path:
                t = (dep[u] - dep[v]) / L; o = U - t; c = lump[v]
                A = A + c * o * o; B = B + c * o * t; D = D + c * t * t
            top[u], G[u], b1[u], b0[u] = w, U / L, B, Z - U / L
            m1[u] = m1[u] + lump[u] + A; m1[w] = m1[w] + D
            m0[u] = m0[u] + G[u]; m0[w] = m0[w] + G[u]
        R = {u: {} for u in keys}
        for i, u in enumerate(keys):
            for v in keys[:i]: R[u][v] = R[v][u] = R[top[u]][v]
            R[u][u] = dep[u]
        s.R = [[R[u][v] for v in ports] for u in ports]
        S, acc, a, h = {u: Z for u in [0] + keys}, {u: {} for u in [0] + keys}, {}, {}
        for u in reversed(keys):
            c = G[u]
            if u in idx: h[u] = {idx[u]: U}
            else:
                d = c + S[u]; a[u] = c / d; h[u] = {k: x / d for k, x in acc[u].items()}
                c = c * S[u] / d
            S[top[u]] = S[top[u]] + c; add(acc[top[u]], G[u], h[u])
        for u in keys:
            if u not in idx and top[u]: add(h[u], a[u], h[top[u]])
        def lap(diag, off):
            W = {u: {} for u in keys}
            for u in keys:
                add(W[u], diag[u], h[u]); w = top[u]
                if w: add(W[u], off[u], h[w]); add(W[w], off[u], h[u])
            return W
        W = lap(m0, b0); s.Y0 = [W[u] for u in ports]
        W = lap(m1, b1); s.Y1 = [{} for _ in ports]
        for u in keys:
            for i, x in h[u].items(): add(s.Y1[i], x, W[u])
    def solve(s, f, x):       # upper bounds: node potentials, currents into ports
        cur, q, out = f[:], [0] * (s.n + 1), [0] * s.m
        par, idx, g, a, d = s.par, s.idx, s.g, s.a, s.d
        for v in reversed(s.order):
            cur[par[v]] += up(g[v] * x[idx[v]]) if v in idx else up(a[v] * cur[v])
        for v in s.order:
            if v in idx: q[v] = x[idx[v]]; out[idx[v]] = cur[v] + up(g[v] * q[par[v]])
            else: q[v] = up(d[v] * cur[v] + a[v] * q[par[v]])
        return q, out
    def mom(s, x):            # upper bounds for Y1*x and M0*x, x >= 0
        z = [0] * s.m
        q, _ = s.solve([0] * (s.n + 1), x)
        q, y = s.solve([up(c * t) for c, t in zip(s.cap, q)], z)
        return y, s.solve([up(c * t) for c, t in zip(s.cap, q)], z)[1]
def norm(F):                  # Collatz-Wielandt upper bound, positive F
    x, best = [1 << 40] * len(F), None
    for _ in range(24):
        y = [sum(map(mul, r, x)) for r in F]
        z = [sum(map(mul, c, y)) for c in zip(*F)]
        lam = max(cdiv(c, d) for c, d in zip(z, x)); t = max(z)
        best = lam if best is None else min(best, lam)
        x = [(c << 40) // t + (1 << 20) for c in z]
    return isqrt(best) + 1
def violates(rows, limit):    # True only if some explicit v has ||rows v|| > limit ||v||
    M = [[(x.l + x.h) >> 1 for x in r] for r in rows]; cols = list(zip(*M))
    v = [1 << 20] * len(cols)
    v[max(range(len(v)), key=lambda k: sum(x * x for x in cols[k]))] = 1 << 40
    for _ in range(16):
        y = [sum(map(mul, r, v)) for r in M]; z = [sum(map(mul, c, y)) for c in cols]
        t = max(map(abs, z))
        if not t: return False
        v = [(x << 40) // t for x in z]
    q = 0
    for r in rows:
        lo = sum((x.l if c >= 0 else x.h) * c for x, c in zip(r, v))
        hi = sum((x.h if c >= 0 else x.l) * c for x, c in zip(r, v))
        q += max(lo, -hi, 0) ** 2
    return isqrt(q) > limit * (isqrt(sum(c * c for c in v)) + 1)
def certify(a, b, p, q, hi, tol):
    try:
        need(all(type(x) in (int, Fraction) and x >= 0 for x in (hi, tol)), "bad hi/tol")
        p, q = list(p), list(q); need(len(p) == len(q), "port count mismatch")
        A, B = Net(a, p), Net(b, q)
    except (ValueError, TypeError, ZeroDivisionError) as e:
        return dict(status="INCONCLUSIVE", upper=None, reason="input/precision: %s" % e)
    if a == b and p == q: return dict(status="PASS", upper=Fraction(0), reason="identical networks")
    m = len(p); F0, F1 = [{} for _ in p], [{} for _ in p]
    for j in range(m): add(A.Y1[j], I(-ONE, -ONE), B.Y1[j])      # A.Y1 becomes D1
    for i in range(m):
        for j in range(m):
            add(F0[i], B.R[i][j] - A.R[i][j], A.Y0[j]); add(F1[i], B.R[i][j], A.Y1[j])
    F0, F1 = ([[r.get(k, Z) for k in range(m)] for r in F] for F in (F0, F1))
    one = [ONE] * m; z = [sum(B.R[i][j].h for i in range(m)) for j in range(m)]
    s1 = [x + y for x, y in zip(A.mom(one)[1], B.mom(one)[1])]
    az = A.mom(z)[1]; yz, mz = B.mom(z)
    def parts(w):
        W = iv(w); w1 = W.h; w2 = up(w1 * w1)
        F = [[isqrt(x.mag() ** 2 + up(w1 * y.mag()) ** 2) + 1 for x, y in zip(r, t)] for r, t in zip(F0, F1)]
        yf, mf = B.mom([sum(r) for r in F])
        t = [up(w2 * (s1[j] + mf[j]) + w1 * yf[j]) for j in range(m)]
        c = [up(w1 * yz[j] + w2 * mz[j]) for j in range(m)]
        row = max(up(sum(B.R[i][j].h * t[j] for j in range(m))) for i in range(m))
        col = max(up(w2 * (az[k] + mz[k]) + sum(F[i][k] * c[i] for i in range(m))) for k in range(m))
        return norm(F), isqrt(row * col) + 1, F0 + [[W * y for y in r] for r in F1]
    nf, nt, rows = parts(hi); upper = Fraction(nf + nt, ONE)
    if upper <= tol: return dict(status="PASS", upper=upper, reason="uniform bound <= tol")
    for w in [hi] + [Fraction(hi) / d for d in (4, 16, 64)] + [Fraction(0)]:
        if w != hi: _, nt, rows = parts(w)
        if violates(rows, iv(tol).h + nt):
            return dict(status="FAIL", upper=upper, reason="proven violation at w=%s" % w)
    return dict(status="INCONCLUSIVE", upper=upper, reason="upper > tol; no violation proven")
def chain_case(n, m):         # uniform chain and its port-only reduction
    r, c = Fraction(100, n - 1), Fraction(1, n * 10**13)
    p = [1 + j * (n - 1) // (m - 1) for j in range(m)]; cb = [c] * m
    for j in range(m - 1):
        for i in range(p[j] + 1, p[j + 1]):
            t = Fraction(i - p[j], p[j + 1] - p[j]); cb[j] += c * (1 - t); cb[j + 1] += c * t
    a = (n, [(i, i + 1, r) for i in range(1, n)] + [(n, 0, 50)], [(i, 0, c) for i in range(1, n + 1)])
    b = (m, [(j + 1, j + 2, r * (p[j + 1] - p[j])) for j in range(m - 1)] + [(0, m, 50)],
         [(0, j + 1, x) for j, x in enumerate(cb)])
    return a, b, p, list(range(1, m + 1))
def brute(net, ports, w):
    n, res, caps = net; M = [[0j] * n + [float(i + 1 == p) for p in ports] for i in range(n)]
    for u, v, r in res:
        for x, y in ((u, v), (v, u)):
            if x: M[x - 1][x - 1] += 1 / r
            if x and y: M[x - 1][y - 1] -= 1 / r
    for u, v, c in caps: M[(u or v) - 1][(u or v) - 1] += 1j * float(w * c)
    for k in range(n):
        M[k] = [x / M[k][k] for x in M[k]]
        for i in range(n):
            if i != k: f = M[i][k]; M[i] = [x - f * y for x, y in zip(M[i], M[k])]
    return [M[p - 1][n:] for p in ports]
def tests():
    a, b = (1, [(1, 0, 1)], [(1, 0, 1)]), (1, [(1, 0, 1)], [])
    r = certify(a, b, [1], [1], 1, 2)
    assert r["status"] == "PASS" and abs(r["upper"] - 1) < Fraction(1, 10**9)
    assert certify(a, b, [1], [1], 1, Fraction(1, 2))["status"] == "FAIL"
    assert certify(a, (1, [(0, 1, 2)], []), [1], [1], 0, Fraction(1, 2))["status"] == "FAIL"
    c2 = (1, [(1, 0, 1)], [(0, 1, 2)])
    assert certify(a, c2, [1], [1], 1, Fraction(1, 2))["status"] == "INCONCLUSIVE"
    for n, m in ((3, 2), (200, 8)):
        assert certify(*chain_case(n, m), 6300000000, Fraction(1, 10))["status"] == "PASS"
    g = random.Random(1)
    for _ in range(40):
        n = g.randint(2, 8); E = [(v, g.randint(1, v - 1)) for v in range(2, n + 1)] + [(0, g.randint(1, n))]
        a, b = ((n, [(u, v, Fraction(g.randint(20, 23), 10)) for u, v in E],
                 [(v, 0, g.randint(1, 4)) for v in range(1, n + 1)]) for _ in "ab")
        p = g.sample(range(1, n + 1), g.randint(1, n)); hi = Fraction(1, g.randint(20, 300))
        r = certify(a, b, p, p, hi, Fraction(1, 5)); assert r["upper"] is not None
        for w in (0, hi / 2, hi):
            za, zb = brute(a, p, w), brute(b, p, w)
            for _ in range(5):
                x = [complex(g.gauss(0, 1), g.gauss(0, 1)) for _ in p]
                va, vb = ([sum(map(mul, t, x)) for t in Q] for Q in (za, zb))
                e = sum(abs(s - t) ** 2 for s, t in zip(va, vb)); d = sum(abs(t) ** 2 for t in va)
                assert (e / d) ** .5 <= float(r["upper"]) + 1e-9
if __name__ == "__main__":
    tests(); print("ok")
