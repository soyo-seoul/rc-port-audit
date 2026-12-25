"""Exact rational DC effective-resistance oracle and RC reduction auditor.

Limitations: DC effective resistance only (no AC guarantees; capacitors audited
only for mapping-consistent rewiring, self-loop removal, and sum conservation).
Dense O(n^3) Fraction elimination suits small/medium verification, not large
circuits. Tolerances default to zero. Opt into slack only for rounded
outputs. Passive connected multigraphs only (positive finite weights, no loops).
"""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction
from decimal import Decimal
import unittest

_Z, _ONE = Fraction(0), Fraction(1)
_WTOL, _RTOL = Fraction(1, 10**12), Fraction(1, 10**9)

def _is_int(x: object) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)

def _num_frac(val: object, label: str, *, pos: bool = True) -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (int, float, str, Decimal, Fraction)):
        raise ValueError(f"{label} must be real")
    try:
        f = Fraction(val) if isinstance(val, (int, Fraction)) else Fraction(str(val))
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"{label} must be finite") from None
    if pos and f <= _Z:
        raise ValueError(f"{label} must be positive")
    return f

def _val_edges(n: int, edges: object, label: str) -> list[tuple[int, int, Fraction]]:
    if not _is_int(n) or n < 1: raise ValueError("n must be a positive int")
    if not isinstance(edges, (list, tuple)): raise ValueError(f"{label}s must be a sequence")
    out: list[tuple[int, int, Fraction]] = []
    for e in edges:
        if not isinstance(e, (list, tuple)) or len(e) != 3:
            raise ValueError(f"{label} edge must be (u, v, val)")
        u, v, w = e
        if not (_is_int(u) and _is_int(v) and 0 <= u < n and 0 <= v < n):
            raise ValueError(f"{label} node out of range")
        if u == v: raise ValueError(f"{label} self-loop on {u}")
        out.append((u, v, _num_frac(w, f"{label} weight")))
    return out

def _val_ports(n: int, ports: object) -> list[int]:
    if not isinstance(ports, (list, tuple)): raise ValueError("ports must be a sequence")
    out, seen = [], set()
    for p in ports:
        if not _is_int(p) or not (0 <= p < n) or p in seen:
            raise ValueError(f"Invalid or duplicate port {p!r}")
        seen.add(p); out.append(p)
    return out

def _check_connected(n: int, edges: list[tuple[int, int, Fraction]]) -> None:
    if n <= 1: return
    adj: list[list[int]] = [[] for _ in range(n)]
    for u, v, _ in edges: adj[u].append(v); adj[v].append(u)
    seen, stack = {0}, [0]
    while stack:
        for nb in adj[stack.pop()]:
            if nb not in seen: seen.add(nb); stack.append(nb)
    if len(seen) != n: raise ValueError("Resistor network is disconnected")

def exact_ports(n: int, resistors: list | tuple, ports: list | tuple) -> dict[tuple[int, int], Fraction]:
    r_edges = _val_edges(n, resistors, "resistor")
    sp = sorted(_val_ports(n, ports))
    _check_connected(n, r_edges)
    if len(sp) < 2: return {}
    ref = m = n - 1
    rhs = [p for p in sp if p != ref]
    width = m + len(rhs)
    mat = [[_Z] * width for _ in range(m)]
    for u, v, r in r_edges:
        g = _ONE / r
        if u != ref: mat[u][u] += g
        if v != ref: mat[v][v] += g
        if u != ref and v != ref: mat[u][v] -= g; mat[v][u] -= g
    for idx, p in enumerate(rhs): mat[p][m + idx] = _ONE
    for i in range(m):
        pr = next((r for r in range(i, m) if mat[r][i] != _Z), None)
        if pr is None: raise ValueError("Singular Laplacian")
        if pr != i: mat[i], mat[pr] = mat[pr], mat[i]
        piv, ri = mat[i][i], mat[i]
        for r in range(i + 1, m):
            if mat[r][i] != _Z:
                sc, rr = mat[r][i] / piv, mat[r]
                rr[i] = _Z
                for c in range(i + 1, width):
                    if ri[c] != _Z: rr[c] -= sc * ri[c]
    for i in range(m - 1, -1, -1):
        piv, ri = mat[i][i], mat[i]
        for c in range(m, width):
            s = ri[c]
            for j in range(i + 1, m):
                if ri[j] != _Z: s -= ri[j] * mat[j][c]
            ri[c] = s / piv
    col = {p: m + idx for idx, p in enumerate(rhs)}
    out: dict[tuple[int, int], Fraction] = {}
    for i, a in enumerate(sp):
        ca = col.get(a)
        for b in sp[i + 1 :]:
            cb = col.get(b)
            vaa = mat[a][ca] if ca is not None else _Z
            vbb = mat[b][cb] if cb is not None else _Z
            vab = mat[b][ca] if ca is not None and b != ref else _Z
            vba = mat[a][cb] if cb is not None and a != ref else _Z
            out[(a, b)] = vaa + vbb - vab - vba
    return out

def audit(
    n: int, resistors: list | tuple, capacitors: list | tuple,
    ports: list | tuple, budget: float, result: dict,
    *, weight_tol: Fraction = _Z, report_tol: Fraction = _Z,
) -> dict:
    c_orig, p_orig = _val_edges(n, capacitors, "capacitor"), _val_ports(n, ports)
    if len(p_orig) < 2: raise ValueError("need two or more ports")
    b_frac = _num_frac(budget, "budget", pos=False)
    if not (_Z <= b_frac < _ONE): raise ValueError("budget must be in [0, 1)")
    wtol = _num_frac(weight_tol, "weight_tol", pos=False)
    rtol = _num_frac(report_tol, "report_tol", pos=False)
    if wtol < _Z or rtol < _Z: raise ValueError("tolerances must be nonnegative")
    before = exact_ports(n, resistors, p_orig)
    errs: list[str] = []
    req = {"n", "resistors", "capacitors", "ports", "mapping", "before", "after", "history"}
    if not isinstance(result, dict) or req - result.keys():
        return {"ok": False, "errors": ["Missing required keys"], "before": before, "after": {}, "rel_errors": {}, "max_rel_error": _Z}
    if not isinstance(result["history"], (list, tuple)): errs.append("history must be a sequence")
    n_new, mp = result["n"], result["mapping"]
    ok_map = _is_int(n_new) and 1 <= n_new <= n and isinstance(mp, list) and len(mp) == n
    if not ok_map or not all(_is_int(x) and 0 <= x < n_new for x in mp) or set(mp) != set(range(n_new)):
        errs.append("Invalid or non-compact mapping / reduced n"); ok_map = False
    ok_ports = False
    if not isinstance(result["ports"], (list, tuple)) or not all(_is_int(p) for p in result["ports"]):
        errs.append("result['ports'] must be an int sequence")
    elif ok_map:
        exp_p = [mp[p] for p in p_orig]
        if list(result["ports"]) != exp_p: errs.append("Port order/mapping mismatch")
        elif len(set(exp_p)) != len(p_orig): errs.append("Distinct ports merged")
        else: ok_ports = True
    if ok_map:
        try: c_new = _val_edges(n_new, result["capacitors"], "reduced capacitor")
        except ValueError as exc: errs.append(str(exc))
        else:
            ec, gc = defaultdict(Fraction), defaultdict(Fraction)
            for u, v, c in c_orig:
                nu, nv = mp[u], mp[v]
                if nu != nv: ec[(nu, nv) if nu < nv else (nv, nu)] += c
            for u, v, c in c_new: gc[(u, v) if u < v else (v, u)] += c
            if set(ec) != set(gc): errs.append("Rewired capacitor topology mismatch")
            elif any(abs(gc[k] - ec[k]) > wtol * ec[k] for k in ec): errs.append("Capacitor weight mismatch")
    after, rels, max_rel, after_ok = {}, {}, _Z, False
    if ok_map and ok_ports:
        try: a_new = exact_ports(n_new, result["resistors"], result["ports"])
        except ValueError as exc: errs.append(f"Reduced resistors invalid: {exc}")
        else:
            after_ok, lim = True, b_frac + wtol * (_ONE + b_frac)
            for pair, r0 in before.items():
                nu, nv = mp[pair[0]], mp[pair[1]]
                r1 = a_new[(nu, nv) if nu < nv else (nv, nu)]
                after[pair] = r1; rel = abs(r1 - r0) / r0; rels[pair] = rel
                if rel > max_rel: max_rel = rel
                if rel > lim: errs.append(f"Budget exceeded on {pair}")
    for name, ex in (("before", before), ("after", after)):
        if name == "after" and not after_ok: continue
        rep = result[name]
        if not isinstance(rep, dict) or set(rep) != set(ex):
            errs.append(f"result['{name}'] keys mismatch"); continue
        for k, ev in ex.items():
            try:
                if abs(_num_frac(rep[k], f"{name}[{k}]") - ev) > rtol * ev:
                    errs.append(f"result['{name}'][{k}] disagrees with exact")
            except ValueError as exc: errs.append(str(exc))
    return {"ok": not errs, "errors": errs, "before": before, "after": after, "rel_errors": rels, "max_rel_error": max_rel}

class TestOracle(unittest.TestCase):
    def test_exact_ports_and_invalid_inputs(self) -> None:
        bridge = [(0, 1, 1), (0, 2, 1), (1, 3, 1), (2, 3, 1), (1, 2, 1)]
        got = exact_ports(4, bridge, [3, 1, 0, 2])
        self.assertEqual((got[(0, 3)], got[(1, 2)], got[(0, 1)]), (Fraction(1), Fraction(1, 2), Fraction(5, 8)))
        self.assertEqual(exact_ports(2, [(0, 1, 1), (1, 0, 1), (0, 1, 1)], [0, 1]), {(0, 1): Fraction(1, 3)})
        for bad in [(3, [(0, 1, 1)], [0, 2]), (2, [(0, 0, 1), (0, 1, 1)], [0, 1]), (2, [(0, 1, -1)], [0, 1]), (2, [(0, 1, float("nan"))], [0, 1]), (2, [(0, 1, 1)], [0, 0])]:
            with self.assertRaises(ValueError): exact_ports(*bad)
        with self.assertRaises(ValueError): audit(2, [(0, 1, 1)], [], [0, 1], 1.0, {})
    def test_audit_good_float_rounding_and_rewiring(self) -> None:
        R, C, P = [(0, 1, 1), (0, 1, 1), (0, 1, 1), (1, 2, 2)], [(0, 1, 0.5), (0, 2, 0.1), (1, 2, 0.2)], [2, 0]
        res = {"n": 2, "resistors": [(0, 1, 7.0 / 3.0)], "capacitors": [(0, 1, 0.1 + 0.2)], "ports": [1, 0], "mapping": [0, 0, 1], "before": {(0, 2): 7.0 / 3.0}, "after": {(0, 2): 7.0 / 3.0}, "history": ["merge"]}
        rep = audit(3, R, C, P, 0.0, res, weight_tol=_WTOL, report_tol=_RTOL)
        self.assertTrue(rep["ok"], rep["errors"]); self.assertEqual(rep["before"][(0, 2)], Fraction(7, 3))
    def test_audit_good_and_over_budget(self) -> None:
        R, C, P = [(0, 1, 100), (1, 2, 2), (2, 3, 100)], [(0, 2, 1e-12), (1, 3, 2e-12)], [0, 3]
        good = {"n": 3, "resistors": [(0, 1, 100.0), (1, 2, 100.0)], "capacitors": [(0, 1, 1e-12), (1, 2, 2e-12)], "ports": [0, 2], "mapping": [0, 1, 1, 2], "before": {(0, 3): 202.0}, "after": {(0, 3): 200.0}, "history": ["c"]}
        ok_rep = audit(4, R, C, P, 0.01, good)
        self.assertTrue(ok_rep["ok"]); self.assertEqual(ok_rep["rel_errors"][(0, 3)], Fraction(1, 101))
        self.assertFalse(audit(4, R, C, P, 0.005, good)["ok"])
    def test_audit_bad_topology_mapping_and_forged_report(self) -> None:
        R, C, P = [(0, 1, 100), (1, 2, 2), (2, 3, 100)], [(0, 2, 1e-12), (1, 3, 2e-12)], [0, 3]
        good = {"n": 3, "resistors": [(0, 1, 100.0), (1, 2, 100.0)], "capacitors": [(0, 1, 1e-12), (1, 2, 2e-12)], "ports": [0, 2], "mapping": [0, 1, 1, 2], "before": {(0, 3): 202.0}, "after": {(0, 3): 200.0}, "history": ["c"]}
        for patch in [{"mapping": [0, 0, 0, 0], "n": 1, "ports": [0, 0]}, {"ports": [2, 0]}, {"mapping": [0, 1, 1, 3], "n": 4, "ports": [0, 3]}, {"capacitors": [(0, 1, 1e-12), (1, 1, 2e-12)]}, {"capacitors": [(0, 1, 1e-12), (1, 2, 3e-12)]}, {"resistors": [(0, 1, 100.0)]}, {"after": {(0, 3): 202.0}}]:
            self.assertFalse(audit(4, R, C, P, 0.01, {**good, **patch})["ok"])
