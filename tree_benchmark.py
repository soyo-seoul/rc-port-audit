"""Independent verification & benchmark harness for tree_opt vs rc_port_audit.reducer.reduce_dc."""
from collections import deque
from fractions import Fraction
from itertools import combinations
import math, sys, time
from rc_port_audit.reducer import reduce_dc
from spef_benchmark import parse_spef
from tree_opt import optimize_tree

BUDGETS = (Fraction(1, 100), Fraction(1, 10))

def tree_adj(n, res):
    if type(n) is not int or n < 1 or len(res) != n - 1: return None
    adj = [[] for _ in range(n)]
    for i, (u, v, r) in enumerate(res):
        if not (type(u) is int and type(v) is int and 0 <= u < n and 0 <= v < n and u != v and Fraction(r) > 0): return None
        adj[u].append((v, i)); adj[v].append((u, i))
    seen, q = {0}, deque([0])
    while q:
        for v, _ in adj[q.popleft()]:
            if v not in seen: seen.add(v); q.append(v)
    return adj if len(seen) == n else None

def pair_paths(adj, res, ports):
    ps, paths = sorted(set(ports)), []
    for i, s in enumerate(ps):
        par, q = {s: None}, deque([s])
        while q:
            u = q.popleft()
            for v, ei in adj[u]:
                if v not in par: par[v] = (u, ei); q.append(v)
        for t in ps[i + 1:]:
            edges, cur = [], t
            while cur != s: cur, ei = par[cur]; edges.append(ei)
            paths.append((tuple(edges), sum((Fraction(res[e][2]) for e in edges), Fraction(0))))
    return paths

def verify(res, paths, b, idx):
    m, s = len(res), set(idx)
    if len(s) != len(idx) or any(type(e) is not int or not (0 <= e < m) for e in s): return False
    return all(sum((Fraction(res[e][2]) for e in es if e in s), Fraction(0)) <= b * orig for es, orig in paths)

def exact_opt(res, paths, b):
    w = [Fraction(r) for _, _, r in res]
    d = math.lcm(*(x.denominator for x in w))
    wi, bn, bd = [int(x * d) for x in w], b.numerator, b.denominator
    con = [(es, bn * sum(wi[e] for e in es)) for es, _ in paths]
    cand = [e for e in range(len(res)) if all(bd * wi[e] <= lim for es, lim in con if e in es)]
    for k in range(len(cand), 0, -1):
        if any(all(bd * sum(wi[e] for e in es if e in s) <= lim for es, lim in con) for c in combinations(cand, k) for s in (set(c),)): return k
    return 0

def eval_tree(n, res, ports, b, adj=None):
    paths = pair_paths(tree_adj(n, res) if adj is None else adj, res, ports)
    t0 = time.perf_counter(); opt = optimize_tree(n, list(res), list(ports), b); t_opt = time.perf_counter() - t0
    t0 = time.perf_counter(); bl = reduce_dc(n, list(res), [], list(ports), b); t_bl = time.perf_counter() - t0
    idx, mp = opt["indices"], bl["mapping"]
    opt_ok = type(opt.get("count")) is int and opt["count"] == len(idx) and verify(res, paths, b, idx)
    rep = mp.get if isinstance(mp, dict) else (lambda u: mp[u])
    bl_ok = verify(res, paths, b, [i for i, (u, v, _) in enumerate(res) if rep(u) is not None and rep(u) == rep(v)])
    return opt["count"], n - bl["n"], opt_ok, bl_ok, (exact_opt(res, paths, b) if n <= 10 else None), t_opt, t_bl, paths

def run_standalone():
    F, ok_all = Fraction, True
    cases = [
        ("greedy_ce_1pct", 7, [(0, 1, F(493)), (1, 2, F(7)), (0, 3, F(991)), (3, 4, F(9)), (0, 5, F(991)), (5, 6, F(9))], [2, 4, 6], F(1, 100), 2, True),
        ("greedy_ce_10pct", 7, [(0, 1, F(43)), (1, 2, F(7)), (0, 3, F(91)), (3, 4, F(9)), (0, 5, F(91)), (5, 6, F(9))], [2, 4, 6], F(1, 10), 2, True),
        ("off_backbone", 5, [(0, 1, F(10)), (1, 2, F(1)), (1, 3, F(100)), (3, 4, F(50))], [0, 2], F(1, 100), 2, False),
    ]
    print("Standalone tests:")
    for name, n, res, ports, b, want, is_ce in cases:
        oc, bc, ook, bok, ex, _, _, paths = eval_tree(n, res, ports, b)
        g = []
        for e in sorted(range(len(res)), key=lambda i: (res[i][2], i)):
            if verify(res, paths, b, g + [e]): g.append(e)
        ok = ook and bok and ex == want and oc == want and oc >= bc and (not is_ce or len(g) < want); ok_all &= ok
        print(f"  {name} beta={b}: opt={oc} exact={ex} greedy={len(g)} bl={bc} bl_ok={bok} ok={ok}")
    return ok_all

def run_spef(path):
    t_all, (nets, meta), trees, ok_all = time.perf_counter(), parse_spef(path), [], True
    for d in nets:
        n, res, ports = d["n"], d["res"], d["ports"]; up = set(ports)
        if 4 <= n <= 45 and 2 <= len(up) <= 8 and all(type(p) is int and 0 <= p < n for p in up) and (adj := tree_adj(n, res)):
            trees.append((d["name"], n, res, ports, adj))
    print(f"SPEF {path}: total={len(nets)} window_trees={len(trees)} meta={meta}")
    for b in BUDGETS:
        ook = bok = ex_n = ex_ok = gt = eq = lt = so = sb = 0; to = tb = 0.0; gains, regs, ties = [], [], []
        for name, n, res, ports, adj in trees:
            oc, bc, v_o, v_b, ex, dt_o, dt_b, _ = eval_tree(n, res, ports, b, adj)
            ook += v_o; bok += v_b; so += oc; sb += bc; to += dt_o; tb += dt_b
            if ex is not None: ex_n += 1; ex_ok += (oc == ex)
            if oc > bc: gt += 1; gains.append((oc - bc, name, n, len(ports), oc, bc))
            elif oc == bc: eq += 1; ties.append((name, n, len(ports), oc, bc)) if len(ties) < 2 else None
            else: lt += 1; regs.append((bc - oc, name, n, len(ports), oc, bc))
        ok_all &= (ook == len(trees) and ex_ok == ex_n and lt == 0)
        print(f"beta={b}: trees={len(trees)} opt_ok={ook}/{len(trees)} bl_ok={bok}/{len(trees)} exact<=10={ex_ok}/{ex_n} gain={gt} tie={eq} reg={lt} shorts={so}vs{sb} ({so - sb:+d}) t_opt={to:.3f}s t_bl={tb:.3f}s")
        gains.sort(reverse=True); print("  strict_gain:", [f"{nm}(n={n},p={p},{o}>{c},+{d})" for d, nm, n, p, o, c in gains[:3]])
        print("  no_regression:", ("PASS", [f"{nm}(n={n},p={p},{o}={c})" for nm, n, p, o, c in ties]) if lt == 0 else ("FAIL", [f"{nm}({o}<{c})" for _, nm, _, _, o, c in regs[:3]]))
    print(f"Total elapsed: {time.perf_counter() - t_all:.3f}s"); return ok_all

if __name__ == "__main__":
    ok = run_standalone() & (run_spef(sys.argv[1]) if len(sys.argv) > 1 else (print("Usage: python tree_benchmark.py <path.spef>") or True))
    sys.exit(0 if ok else 1)
