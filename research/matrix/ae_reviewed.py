"""ae_reviewed.py - rigorous band certificate for PRIMA1/PRIMA2/SparseRC-tree.
Usage: python ae_reviewed.py [--limit NETS] [--total S] [--case S] [--check]
CSV on stdout, summary on stderr, no file writes."""
import os
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse, csv, sys, time
from fractions import Fraction
from math import inf, isfinite, nextafter, sqrt
import numpy as np
from scipy.linalg import eigh, inv, orth, solve
from cases import physical, load

WMAX = 6300000000
THI = 0.1                       # binary64 0.1 is > 1/10: used for FAIL
TLO = nextafter(0.1, 0.0)       # < 1/10: used for PASS
u0 = 1.2e-16                    # > 2^-53

# ---------- balls: exact matrix = m + error, ||error||_2 <= r ----------
def up(x):                      # absorbs scalar roundoff of short formulas
    return x*(1+1e-12)+1e-290
def g(k):                       # real/complex inner product of length k
    return (4*k+20)*u0
def fro(A):                     # upper bound of the Frobenius norm
    return float(np.linalg.norm(A))*(1+(2*A.size+20)*2*u0)+1e-140

class Ball:
    __slots__ = ("m", "r", "n")
    def __init__(s, m, r=0., n=None):
        s.m, s.r, s.n = m, r, fro(m) if n is None else n
        if not (isfinite(s.n) and isfinite(r)):
            raise ArithmeticError("nonfinite enclosure")
    @property
    def T(s): return Ball(s.m.T, s.r, s.n)
    @property
    def H(s): return Ball(s.m.conj().T, s.r, s.n)
    @property
    def sup(s): return up(s.n+s.r)
    def fat(s, d): return Ball(s.m, up(s.r+d), s.n)

def mul(A, B):
    k = A.m.shape[1]
    return Ball(A.m@B.m, up(g(k)*A.n*B.n+A.n*B.r+A.r*B.n+A.r*B.r))
def sub(A, B):
    m = A.m-B.m; n = fro(m)
    return Ball(m, up(A.r+B.r+2*u0*n), n)
def scal(z, A):
    m = z*A.m; n = fro(m)
    return Ball(m, up(abs(z)*A.r+8*u0*n), n)
def cheap(E):                   # ||E||_2 <= sqrt(||E*E||_F)
    A = Ball(E.m, 0., E.n)
    return up(sqrt(mul(A.H, A).sup)+E.r)
def spec(E):
    """Rigorous (upper, lower) for ||E||_2; eigh is only a guess."""
    A = Ball(E.m, 0., E.n); H = mul(A.H, A)
    lam, Q = np.linalg.eigh(H.m); q = Ball(Q); QL = Q*lam
    F = sub(mul(H, q), Ball(QL, up(4*u0*fro(QL))))
    eta = sub(mul(q.H, q), Ball(np.eye(len(lam)))).sup
    if eta > .5: raise ArithmeticError("eigenbasis not verified")
    top = up((float(np.abs(lam).max())*sqrt(1+eta)+F.sup)/sqrt(1-eta))
    v = Ball(Q[:, -1:]); y = mul(A, v)
    a = max(0., float(np.linalg.norm(y.m))*(1-1e-12)-up(y.r))
    a = a/v.n*(1-1e-12)-up(E.r)
    return up(sqrt(top)+E.r), max(0., a)*(1-1e-12)

# ---------- supplied floating-point basis construction ----------
def matrices(a, p):
    n, r, c = a
    G = np.zeros((n, n)); C = np.zeros_like(G)
    for x, y, z in r:
        f0 = 1/float(z)
        for i, j, f in ((x,x,f0), (y,y,f0), (x,y,-f0), (y,x,-f0)):
            if i and j: G[i-1, j-1] += f
    for x, y, z in c: C[x-1, x-1] += float(z)
    return G, C, np.eye(n)[:, np.array(p)-1]

def basis(G, C, B, method):
    if method == "SparseRC-tree":
        keep = np.flatnonzero(B.any(1) | ((G < 0).sum(1) >= 3))
        ii = np.setdiff1d(np.arange(len(G)), keep)
        V = np.eye(len(G))[:, keep]
        if len(ii):
            V[ii] = solve(G[np.ix_(ii, ii)], -G[np.ix_(ii, keep)],
                          assume_a="pos")
        return V
    V = orth(solve(G, B, assume_a="pos"))
    if method == "PRIMA2":
        W = solve(G, C@V, assume_a="pos"); wn = float(np.linalg.norm(W))
        for _ in range(2): W -= V@(V.T@W)
        if wn > 0. and W.size:
            Q, s, _ = np.linalg.svd(W, full_matrices=False)
            V = np.column_stack((V, Q[:, s > 1e-11*wn]))
    if not np.linalg.norm(V.T@V-np.eye(V.shape[1])) < 1e-4:
        raise ArithmeticError("basis orthogonality")
    return V

# ---------- full model in exact tree-energy coordinates ----------
class Net:
    def __init__(s, a, p):
        n, r, c = a
        if not p or len(set(p)) != len(p) or any(k < 1 or k > n for k in p):
            raise ValueError("bad ports")
        adj = [[] for _ in range(n+1)]
        for x, y, z in r:
            z = Fraction(z)
            if z <= 0 or x == y or not (0 <= x <= n and 0 <= y <= n):
                raise ValueError("bad resistor")
            adj[x].append((y, z)); adj[y].append((x, z))
        if len(r) != n or len(adj[0]) != 1:
            raise ValueError("not a singly grounded tree")
        par = [0]*(n+1); R = [None]*(n+1); seen = {0}; order = [0]
        for x in order:                    # list grows: BFS
            for y, z in adj[x]:
                if y not in seen:
                    seen.add(y); par[y] = x; R[y] = z; order.append(y)
        if len(order) != n+1: raise ValueError("disconnected")
        cd = [Fraction(0)]*(n+1)           # exact scaled subtree caps
        for x, y, z in c:
            z = Fraction(z)
            if y != 0 or not (1 <= x <= n) or z < 0: raise ValueError("bad capacitor")
            cd[x] += z*WMAX
        for y in reversed(order[1:]):
            if par[y]: cd[par[y]] += cd[y]
        path = np.zeros((n, n))            # path[i,e]: edge e on path i->0
        for y in order[1:]:
            if par[y]: path[y-1] = path[par[y]-1]
            path[y-1, y-1] = 1
        if any(z < Fraction(1, 1 << 1000) or z > Fraction(1 << 1000) for z in R[1:]):
            raise ValueError("extreme resistor")
        s.sq = np.sqrt(np.array([float(z) for z in R[1:]]))
        d = np.array([float(z) for z in cd[1:]])
        J = path*d[:, None]
        M = (J+J.T-np.diag(d))*np.outer(s.sq, s.sq)
        s.M = Ball(M, up(10*u0*fro(M))); s.Mn = s.M.sup
        b = s.sq[:, None]*path[np.array(p)-1].T
        s.b = Ball(b, up(4*u0*fro(b)))
        s.par = np.array(par[1:])-1
        s.n, s.p = n, len(p)
        s.lam, s.Q = np.linalg.eigh(M); s.Qb = s.Q.T@b
        s.num = matrices(a, p); s.last = None

    def full(s, x):
        if x == 1. and s.last is not None: return s.last
        X = Ball(s.Q@(s.Qb/(1+1j*x*s.lam)[:, None])); P = mul(s.M, X)
        rx = sub(sub(s.b, X), scal(1j*x, P)).sup     # ||K||_2 <= 1
        X = X.fat(rx); P = P.fat(s.Mn*rx)
        Z = mul(X.T, s.b)
        W = Ball(inv(Z.m))                 # any exact float matrix is valid
        f0 = cheap(sub(mul(Z, W), Ball(np.eye(s.p))))
        N = mul(P.T, mul(X, W))            # true slope of Za W is -jN
        out = X, W, N, f0, cheap(N), up(cheap(P)*cheap(mul(P, W)))
        if x == 1.: s.last = out
        return out

# ---------- exact projection onto range of the stored binary64 V ----------
class Reduced:
    def __init__(s, net, V):
        s.net = net
        z = np.where((net.par < 0)[:, None], V, V-V[net.par])
        z = z/net.sq[:, None]
        Ti = inv(np.linalg.qr(z, mode="r")); k = V.shape[1]
        s.U = Ball(z@Ti, up((g(k)+8*u0)*fro(np.abs(z)@np.abs(Ti)) + 1e-300*fro(Ti)))

        Gr = mul(s.U.T, s.U); eta = sub(Gr, Ball(np.eye(k))).sup
        if eta > .5: raise ArithmeticError("projection rank not verified")
        s.sig = sqrt(1-eta)*(1-1e-12)      # <= sigma_min(U)
        s.MU = mul(net.M, s.U); Mr = s.U.m.T@s.MU.m
        s.lam, s.S = eigh((Mr+Mr.T)/2, (Gr.m+Gr.m.T)/2)
        s.Sb = s.S.T@(s.U.m.T@net.b.m)

    def at(s, x):
        net = s.net; X, W, N, f0, nn, ra = net.full(x)
        xi = Ball(s.S@(s.Sb/(1+1j*x*s.lam)[:, None]))
        Xh = mul(s.U, xi); Ph = mul(s.MU, xi)
        r = sub(sub(net.b, Xh), scal(1j*x, Ph))
        rx = up(mul(s.U.T, r).sup/s.sig)   # Galerkin solution error
        Xb = Xh.fat(rx); Pb = Ph.fat(net.Mn*rx)
        rho = r.fat((1+abs(x)*net.Mn)*rx)

        E = mul(mul(rho.T, sub(Xb, X)), W)  # (Zb-Za)W = -rho^T K rho W
        T = sub(sub(mul(Pb.T, mul(Xb, W)), N), mul(E, N))
        hi, lo = spec(E); t = spec(T)[0]
        qb = up(cheap(Pb)*cheap(mul(Pb, W)))
        return hi, lo/(1+f0)*(1-1e-12), t, f0, nn, ra, qb

def bound(e, h):
    """Upper bound of ||E(x+d)||_2 for every real |d| <= h."""
    e0, _, t, f0, nn, ra, qb = e
    f = up(f0+h*nn+h*h*ra)
    if f >= .9: return inf
    rem = h*h*(qb+ra+e0*ra)+e0*f0+h*t*f
    return up(e0+h*t+up(rem)/((1-f)*(1-1e-12)))

def radius(e):
    if bound(e, 0.) > TLO: return 0.
    if bound(e, 1.) <= TLO: return 1.
    a, b = 0., 1.
    for _ in range(45):
        m = (a+b)/2
        if bound(e, m) <= TLO: a = m
        else: b = m
    return a if a > 1e-12 else 0.

def certify(red, deadline, maxeval=600):
    todo = [(0., 1., .5)]; k = 0; worst = 0.
    while todo:
        if k >= maxeval or time.perf_counter() > deadline:
            left = sum(q[1]-q[0] for q in todo)
            return ("INCONCLUSIVE", "",
                    f"budget;centers={k};uncovered_fraction={left:.3g}")
        lo, hi, guess = todo.pop()
        c = 1. if k == 0 else max(lo, hi-min((hi-lo)/2, guess))
        e = red.at(c); k += 1; worst = max(worst, bound(e, 0.))
        if e[1] > THI:
            lb = int(e[1]*1e9)/1e9
            return ("FAIL", f"omega={Fraction(c)*WMAX};norm>={lb:.9f}",
                    f"verified_point;centers={k}")
        h = radius(e)
        if h == 0.:
            if hi-lo < 1e-9:
                return "INCONCLUSIVE", "", f"near_tie_or_roundoff;centers={k}"
            if lo < c < hi:
                todo += [(lo, c, (c-lo)/2), (c, hi, (hi-c)/2)]
            else: todo.append((lo, hi, (hi-lo)/2))
            continue
        a = nextafter(c-h, inf); d = nextafter(c+h, -inf)
        if a > lo: todo.append((lo, a, .97*h))
        if d < hi: todo.append((d, hi, .97*h))
    return "PASS", "upper=1/10", f"covered;centers={k};center_estimate={worst:.6g}"

def crosscheck(net, red, V, tag):
    """NONRIGOROUS comparison with rounded reference matrices at omega max."""
    G, C, B = net.num
    Za = B.T@np.linalg.solve(G+1j*WMAX*C, B)
    Gr, Cr, Br = V.T@G@V, V.T@C@V, V.T@B
    Zb = Br.T@np.linalg.solve(Gr+1j*WMAX*Cr, Br)
    v = np.linalg.norm(np.linalg.solve(Za.T, (Zb-Za).T).T, 2)
    e = red.at(1.)
    print(f"check {tag}: reference={v:.9g} enclosure=[{e[1]:.9g},"
          f"{bound(e, 0.):.9g}]", file=sys.stderr, flush=True)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--total", type=float, default=285.)
    ap.add_argument("--case", type=float, default=3.)
    ap.add_argument("--check", action="store_true")
    o = ap.parse_args()
    start = time.perf_counter(); end = start+o.total; count = {}
    out = csv.writer(sys.stdout, lineterminator="\n")
    def row(*q):
        out.writerow(q); sys.stdout.flush()
    row("id", "method", "n", "p", "order", "status",
        "upper_or_witness", "time", "reason")
    for num, line in enumerate(physical()):
        if o.limit and num >= o.limit: break
        name, a, p = load(line); net = None
        for method in ("PRIMA1", "PRIMA2", "SparseRC-tree"):
            t0 = time.perf_counter(); order = ""
            if t0 > end:
                res = "INCONCLUSIVE", "", "global_budget"
            else:
                try:
                    if net is None: net = Net(a, p)
                    V = basis(*net.num, method); order = V.shape[1]
                    red = Reduced(net, V)
                    if o.check: crosscheck(net, red, V, f"{name}/{method}")
                    res = certify(red, min(end, t0+o.case))
                except (ValueError, ArithmeticError, np.linalg.LinAlgError) as ex:

                    res = ("INCONCLUSIVE", "",
                           f"{type(ex).__name__}:{ex}".replace("\n", " "))
            count[res[0]] = count.get(res[0], 0)+1
            row(name, method, a[0], len(p), order, res[0], res[1],
                f"{time.perf_counter()-t0:.4f}", res[2])
    print(count, f"elapsed={time.perf_counter()-start:.1f}s",
          file=sys.stderr)

if __name__ == "__main__":
    main()
