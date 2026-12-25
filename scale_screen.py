"""Experimental exact short screening. Edges carry conductance, not ohms.
Counts denote RHS columns, factorizations and explicit pair checks.
No speed or subquadratic worst-case guarantee. Do not mutate the network
outside propose/commit. A unit budget permits terminal coalescence.
"""
from fractions import Fraction as F
from collections import deque
import random

STATS = {"factorizations": 0, "rhs": 0, "pairs": 0}


class Net:
    def __init__(self, n, edges):
        self.n = n; self.p = list(range(n)); self.g = {i: {} for i in range(n)}
        for u, v, c in edges: self.add(u, v, F(c))
    def find(self, x):
        if type(x) is not int or not 0 <= x < self.n: raise ValueError("invalid node")
        while self.p[x] != x: self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def add(self, u, v, c):
        c = F(c)
        if c <= 0: raise ValueError("expected positive conductance")
        u, v = self.find(u), self.find(v)
        if u == v: return
        self.g[u][v] = self.g[u].get(v, F(0)) + c; self.g[v][u] = self.g[u][v]
    def nodes(self): return [i for i in range(self.n) if self.p[i] == i]
    def copy(self):
        q = Net.__new__(Net); q.n = self.n; q.p = self.p[:]
        q.g = {k: dict(d) for k, d in self.g.items()}; return q
    def contract(self, u, v):
        u, v = self.find(u), self.find(v)
        if u == v: return
        self.p[v] = u
        for w, c in list(self.g[v].items()):
            self.g[w].pop(v, None)
            if w != u: self.g[u][w] = self.g[u].get(w, F(0)) + c; self.g[w][u] = self.g[u][w]
        self.g[v] = {}; self.g[u].pop(u, None)


def solve(net, ground, rhs):
    """Exact grounded-Laplacian solve, one factorization, len(rhs) columns."""
    STATS["rhs"] += len(rhs)
    STATS["factorizations"] += 1
    ns = [v for v in net.nodes() if v != ground]; ix = {v: i for i, v in enumerate(ns)}
    N, K = len(ns), len(rhs); M = [[F(0)] * (N + K) for _ in range(N)]
    for v in ns:
        i = ix[v]
        for w, c in net.g[v].items():
            M[i][i] += c
            if w != ground: M[i][ix[w]] -= c
    for j, b in enumerate(rhs):
        for v, val in b.items():
            if v != ground: M[ix[v]][N + j] += F(val)
    for c in range(N):
        p = next((r for r in range(c, N) if M[r][c]), None)
        if p is None: raise ValueError("disconnected graph")
        M[c], M[p] = M[p], M[c]; pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for r in range(N):
            if r != c and M[r][c]:
                f = M[r][c]; Mr, Mc = M[r], M[c]
                M[r] = [Mr[t] - f * Mc[t] for t in range(N + K)]
    return [dict([(ground, F(0))] + [(v, M[ix[v]][N + j]) for v in ns]) for j in range(K)]


def reff(net, s, t):
    s, t = net.find(s), net.find(t)
    return F(0) if s == t else solve(net, t, [{s: 1}])[0][s]


def all_pairs(net, terms):
    """Dense refresh baseline: k solves + O(k^2) combines -> all terminal-pair resistances."""
    ref = net.find(terms[0])
    xs = dict(zip(terms, solve(net, ref, [{net.find(s): 1} for s in terms])))
    out = {}
    for i, s in enumerate(terms):
        for t in terms[i + 1:]:
            rs, rt = net.find(s), net.find(t); STATS["pairs"] += 1
            out[(min(s, t), max(s, t))] = (xs[s][rs] - xs[s][rt]) - (xs[t][rs] - xs[t][rt])
    return out


def _pref(arr, pred):                      # length of the true-prefix, binary search
    lo, hi = 0, len(arr)
    while lo < hi:
        md = (lo + hi) // 2
        if pred(arr[md]): lo = md + 1
        else: hi = md
    return lo


class ShortFilter:
    def __init__(self, net, terms, beta, *, batch=False):
        self.batch = batch
        self.net = net; self.orig = net.copy(); self.terms = list(terms); self.beta = F(beta)
        if not 0 <= self.beta <= 1 or len(self.terms) < 2: raise ValueError("invalid budget or terminal set")
        if len({net.find(t) for t in self.terms}) != len(self.terms): raise ValueError("terminals must have distinct representatives")
        seen = {net.find(self.terms[0])}
        todo = list(seen)
        while todo:
            for v in net.g[todo.pop()]:
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        if len(seen) != len(net.nodes()): raise ValueError("disconnected graph")
        self.hist = []; self.Rc = {}; self.Ac = {}; self._cand = None; self._build()

    def _build(self):
        net = self.net; own = {}; dq = deque(); order = list(self.terms)
        for t in self.terms: own[net.find(t)] = t; dq.append(net.find(t))
        while dq:                                            # multi-source Voronoi by hops
            v = dq.popleft()
            for w in net.g[v]:
                if w not in own: own[w] = own[v]; dq.append(w)
        reg = {t: set() for t in self.terms}
        for v, t in own.items(): reg[t].add(v)
        for v in net.nodes():
            if v not in own: reg[order[0]].add(v)
        self.nodes = []
        def bld(tl):
            z = {"ts": tl, "vs": set().union(*[reg[t] for t in tl]), "kids": [], "U": F(0)}
            if len(tl) > 1:
                h = len(tl) // 2; z["kids"] = [bld(tl[:h]), bld(tl[h:])]
            self.nodes.append(z); return z
        self.root = bld(order); claimed = set()
        for z in self.nodes:                                 # post-order: tight cuts claim first
            bnd = [(min(v, w), max(v, w), c) for v in z["vs"]
                   for w, c in net.g[v].items() if w not in z["vs"]]
            z["wt"] = F(0)
            if bnd and all((a, b) not in claimed for a, b, _ in bnd):
                claimed.update((a, b) for a, b, _ in bnd)
                z["wt"] = F(1) / sum(c for _, _, c in bnd)
        for z in self.nodes:
            if z["kids"]:
                a, b = z["kids"]; z["g"] = z["wt"] + min(a["g"], b["g"])
                z["lam"] = a["g"] + b["g"]
                z["mu"] = min([x for x in (a["mu"], b["mu"], z["lam"]) if x is not None])
            else: z["g"] = z["wt"]; z["lam"] = z["mu"] = None

    def _spread(self, chi):
        out = {}
        def rec(z):
            if z["kids"]:
                r = [rec(k) for k in z["kids"]]
                lo = min(x for x, _ in r); hi = max(y for _, y in r)
            else: lo = hi = chi[self.net.find(z["ts"][0])]
            out[id(z)] = hi - lo; return lo, hi
        rec(self.root); return out

    def _Rorig(self, s, t):
        k = (min(s, t), max(s, t))
        if self.batch and not self.Rc: self.Rc = all_pairs(self.orig, self.terms)
        if k not in self.Rc: self.Rc[k] = reff(self.orig, s, t)
        return self.Rc[k]

    def _drop(self, s, t):                                   # exact accumulated drop, lazy
        k = (min(s, t), max(s, t)); a, i = self.Ac.get(k, (F(0), 0))
        for ch, rho in self.hist[i:]: a += (ch[s] - ch[t]) ** 2 / rho
        self.Ac[k] = (a, len(self.hist)); return a

    def propose(self, u, v):
        """(True,None) if shorting (u,v) is certified safe, else (False,(s,t)) exact witness."""
        self._cand = None
        net = self.net; ru, rv = net.find(u), net.find(v)
        if ru == rv: self._cand = (u, v, None, None); return (True, None)
        chi = solve(net, rv, [{ru: 1}])[0]; rho = chi[ru]
        sp = self._spread(chi); b = self.beta; stack = [self.root]
        while stack:
            z = stack.pop(); inc = sp[id(z)] ** 2 / rho
            if inc == 0: continue
            if z["mu"] is not None and z["U"] + inc <= b * z["mu"]: continue      # L1
            if not z["kids"]: continue
            if z["U"] + inc > b * z["lam"]:                                       # L2 failed
                bad = self._cross(z, chi, rho)
                if bad: return (False, bad)
            stack += z["kids"]
        self._cand = (u, v, chi, rho); return (True, None)

    def _cross(self, z, chi, rho):                           # L3: output-sensitive 1-D sweep
        nf = self.net.find; thr = self.beta * z["lam"] - z["U"]; a, c = z["kids"]
        C = sorted((chi[nf(t)], t) for t in c["ts"]); R = C[::-1]
        for t in a["ts"]:
            x = chi[nf(t)]
            lo = _pref(C, lambda y: y[0] <= x and (x - y[0]) ** 2 > rho * thr)
            hi = _pref(R, lambda y: y[0] > x and (y[0] - x) ** 2 > rho * thr)
            for y, s in C[:lo] + R[:hi]:
                STATS["pairs"] += 1
                if self._drop(t, s) + (x - y) ** 2 / rho > self.beta * self._Rorig(t, s):
                    return (t, s)
        return None

    def commit(self, u, v):
        net = self.net
        if self._cand is None: raise ValueError("no pending acceptance")
        u2, v2, chi, rho = self._cand
        self._cand = None
        if {net.find(u2), net.find(v2)} != {net.find(u), net.find(v)}:
            raise ValueError("candidate mismatch")
        if chi is None: return
        sp = self._spread(chi)
        self.hist.append(({t: chi[net.find(t)] for t in self.terms}, rho))
        for z in self.nodes: z["U"] += sp[id(z)] ** 2 / rho
        net.contract(u, v)


def _exhaustive(net, terms, beta, Ro, u, v):
    q = net.copy(); q.contract(u, v)
    for k, r in all_pairs(q, terms).items():
        if r < (1 - beta) * Ro[k]: return (False, k)
    return (True, None)


def _rnd(rng, n):
    e = [(i, rng.randrange(i), rng.randrange(1, 5)) for i in range(1, n)]
    e += [(a, b, rng.randrange(1, 5)) for a, b in
          [(rng.randrange(n), rng.randrange(n)) for _ in range(n)] if a != b]
    return Net(n, e)


def test_agreement(trials=20, seed=1):
    rng = random.Random(seed)
    for _ in range(trials):
        n = rng.randrange(5, 8); net = _rnd(rng, n)
        terms = rng.sample(range(n), 4); beta = F(rng.randrange(1, 9), 10)
        Ro = all_pairs(net, terms); flt = ShortFilter(net, terms, beta)
        for _ in range(3):
            es = [(u, w) for u in flt.net.nodes() for w in flt.net.g[u] if u < w]
            if not es: break
            u, w = es[rng.randrange(len(es))]
            got = flt.propose(u, w)
            exp = _exhaustive(flt.net, terms, beta, Ro, u, w)
            assert got[0] == exp[0], (got, exp)
            if got[0]: flt.commit(u, w)
            else:
                s, t = got[1]; q = flt.net.copy(); q.contract(u, w)
                assert reff(q, s, t) < (1 - beta) * Ro[(min(s, t), max(s, t))]
    print("test_agreement ok")


def test_identity(seed=2):
    rng = random.Random(seed); net = _rnd(rng, 7)
    for _ in range(6):
        es = [(u, w) for u in net.nodes() for w in net.g[u] if u < w]
        u, w = es[rng.randrange(len(es))]; s, t = rng.sample(net.nodes(), 2)
        chi = solve(net, w, [{u: 1}])[0]; rho = chi[u]; q = net.copy(); q.contract(u, w)
        assert reff(net, s, t) - reff(q, s, t) == (chi[s] - chi[t]) ** 2 / rho
    print("test_identity ok")


def test_lam_bound(seed=3):
    rng = random.Random(seed)
    for _ in range(4):
        net = _rnd(rng, 8); terms = rng.sample(range(8), 4)
        f = ShortFilter(net.copy(), terms, F(1, 2))
        def walk(z):
            if not z["kids"]: return
            a, b = z["kids"]
            for s in a["ts"]:
                for t in b["ts"]: assert z["lam"] <= reff(net, s, t)
            walk(a); walk(b)
        walk(f.root)
    print("test_lam_bound ok")


def test_shortcut_counterexample():
    """Squared drops are not a metric: hub/triangle slack maintenance is unsound."""
    net = Net(4, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 0, 1)])
    chi = solve(net, 1, [{0: 1}])[0]; rho = chi[0]
    d = lambda s, t: (chi[s] - chi[t]) ** 2 / rho
    assert rho == F(3, 4) and d(0, 1) == F(3, 4) and d(0, 2) == F(1, 3) and d(2, 1) == F(1, 12)
    assert d(0, 1) > d(0, 2) + d(2, 1)
    print("test_shortcut_counterexample ok:", d(0, 1), ">", d(0, 2) + d(2, 1))


def _grid(g):
    ix = lambda i, j: i * g + j; e = []
    for i in range(g):
        for j in range(g):
            if i + 1 < g: e.append((ix(i, j), ix(i + 1, j), 1))
            if j + 1 < g: e.append((ix(i, j), ix(i, j + 1), 1))
    return Net(g * g, e), ix


def benchmark(g=5, beta=F(1, 4), ncand=12, batch=False):
    net, ix = _grid(g)
    terms = [ix(0, j) for j in range(0, g, 2)] + [ix(g - 1, j) for j in range(0, g, 2)]
    cands = [(u, w) for u in net.nodes() for w in net.g[u] if u < w][:ncand]
    s0 = dict(STATS); flt = ShortFilter(_grid(g)[0], terms, beta, batch=batch)
    pre = {k: STATS[k] - s0[k] for k in STATS}; s0 = dict(STATS); acc = 0
    for u, w in cands:
        if flt.net.find(u) == flt.net.find(w): continue
        if flt.propose(u, w)[0]: flt.commit(u, w); acc += 1
    fs = {k: STATS[k] - s0[k] for k in STATS}; s0 = dict(STATS); n2 = _grid(g)[0]; a2 = 0
    Ro = all_pairs(net, terms)
    for u, w in cands:
        if n2.find(u) == n2.find(w): continue
        if _exhaustive(n2, terms, beta, Ro, u, w)[0]: n2.contract(u, w); a2 += 1
    bs = {k: STATS[k] - s0[k] for k in STATS}
    assert acc == a2
    print(f"batch={batch} grid {g}x{g} n={g*g} k={len(terms)} pairs={len(Ro)} beta={beta} cands={len(cands)}")
    print(f"  filter      accepted={acc} preprocess={pre} screen={fs}")
    print(f"  exhaustive  accepted={a2} work={bs}")


if __name__ == "__main__":
    test_identity(); test_shortcut_counterexample(); test_lam_bound(); test_agreement()
    benchmark(5); benchmark(6); benchmark(6, batch=True)
