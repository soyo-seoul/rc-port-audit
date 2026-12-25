#!/usr/bin/env python3
"""Read-only DC resistor-net benchmark for local IEEE 1481 SPEF files."""
from collections import Counter, deque
from fractions import Fraction
import csv, re, statistics, sys, time
from rc_port_audit.filter_neon import reduce_certified as neon
from rc_port_audit.filter_opus import reduce_certified as opus
from rc_port_audit.oracle import audit
from rc_port_audit.reducer import reduce_dc

R_UNITS = {"OHM": 1, "KOHM": 1000}
COMMENT_RE = re.compile(r'("[^"]*")|//[^\n]*|/\*[\s\S]*?\*/')
MIN_N, MAX_N, MIN_P, MAX_P, REPEATS = 4, 45, 2, 8, 3

def parse_spef(path):
    with open(path, "r", encoding="utf-8", errors="strict") as fh:
        text = COMMENT_RE.sub(lambda m: m.group(1) or " ", fh.read())
    has_spef, r_scale, delim = False, None, ":"
    name_map, nets, losses = {}, [], Counter()
    in_nm, in_rnet, in_par, cur = False, False, False, None
    total_d, cap_omitted = 0, 0

    def resolve(tok):
        h, sep, t = tok.partition(delim)
        if h.startswith("*") and h[1:].isdigit():
            if h not in name_map:
                raise ValueError(f"Unresolved *NAME_MAP token: {tok}")
            h = name_map[h]
        return h + sep + t

    def finalize(net):
        if net["bad"]:
            losses[net["bad"]] += 1; return
        if not net["res"]:
            losses["no_res"] += 1; return
        if len(net["conn"]) < 2:
            losses["lt2_ports"] += 1; return
        nodes = sorted({x for u, v, _ in net["res"] for x in (u, v)})
        internal = re.compile(re.escape(net["name"] + delim) + r"[0-9]+")
        if any(x not in net["cset"] and not internal.fullmatch(x) for x in nodes):
            losses["undeclared_pin"] += 1
            return
        idx = {nm: i for i, nm in enumerate(nodes)}
        if any(p not in idx for p in net["conn"]):
            losses["unattached_port"] += 1; return
        adj = [[] for _ in nodes]
        res = []
        for u, v, r in net["res"]:
            iu, iv = idx[u], idx[v]
            res.append((iu, iv, r)); adj[iu].append(iv); adj[iv].append(iu)
        seen, q = {0}, deque([0])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); q.append(y)
        if len(seen) != len(nodes):
            losses["disconnected"] += 1; return
        ports = sorted(idx[p] for p in net["conn"])
        par = len(res) - len({(min(u, v), max(u, v)) for u, v, _ in res})
        nets.append({"name": net["name"], "n": len(nodes), "res": res, "ports": ports, "par": par})

    for raw in text.splitlines():
        line = raw.strip()
        if not line: continue
        toks = line.split(); head = toks[0]
        if head in ("*CONN", "*CAP", "*RES", "*INDUC", "*END") and len(toks) != 1:
            raise ValueError(f"Unexpected section suffix: {line}")
        if head in ("*D_NET", "*R_NET") and (cur is not None or in_rnet):
            raise ValueError("Nested net")
        if in_rnet:
            if head == "*END": in_rnet = False
            continue
        if cur is not None:
            if head == "*END":
                finalize(cur); cur = None
            elif head in ("*CONN", "*CAP", "*RES", "*INDUC"):
                cur["sec"] = head
                if head == "*INDUC": cur["bad"] = cur["bad"] or "has_induc"
            elif cur["sec"] == "*CONN":
                if head in ("*P", "*I"):
                    if len(toks) < 3: raise ValueError(f"Malformed *CONN: {line}")
                    nd = resolve(toks[1])
                    if nd not in cur["cset"]: cur["cset"].add(nd); cur["conn"].append(nd)
                elif head not in ("*N", "*C", "*L", "*D", "*S", "*K", "*Q", "*V"):
                    raise ValueError(f"Unexpected *CONN line: {line}")
            elif cur["sec"] == "*CAP":
                if head.isdigit(): cap_omitted += 1
            elif cur["sec"] == "*RES":
                if len(toks) != 4 or not head.isdigit(): raise ValueError(f"Malformed *RES: {line}")
                if r_scale is None: raise ValueError("*RES encountered before *R_UNIT")
                u, v, rv = resolve(toks[1]), resolve(toks[2]), toks[3]
                if ":" in rv: cur["bad"] = cur["bad"] or "multicorner_res"
                else:
                    try: r = Fraction(rv) * r_scale
                    except ValueError as e: raise ValueError(f"Bad resistance: {line}") from e
                    if r <= 0.0: cur["bad"] = cur["bad"] or "nonpositive_r"
                    elif u == v: cur["bad"] = cur["bad"] or "self_loop_res"
                    else: cur["res"].append((u, v, r))
            elif cur["sec"] != "*INDUC":
                raise ValueError(f"Unexpected line in *D_NET: {line}")
            continue
        if in_nm:
            if head.startswith("*") and head[1:].isdigit():
                if len(toks) != 2: raise ValueError(f"Malformed *NAME_MAP: {line}")
                if head in name_map: raise ValueError("Duplicate name index")
                name_map[head] = toks[1]; continue
            in_nm = False
        if head == "*SPEF": has_spef = True
        elif head == "*DELIMITER" and len(toks) == 2: delim = toks[1]
        elif head == "*R_UNIT":
            if len(toks) < 3 or toks[2].upper() not in R_UNITS: raise ValueError(f"Unsupported *R_UNIT: {line}")
            r_scale = Fraction(toks[1]) * R_UNITS[toks[2].upper()]
            if r_scale <= 0.0: raise ValueError(f"Invalid *R_UNIT: {line}")
        elif head == "*NAME_MAP": in_nm = True
        elif head == "*PARASITICS": in_par = True
        elif head == "*R_NET": in_rnet = True; losses["r_net_skipped"] += 1
        elif head == "*D_NET":
            if len(toks) < 3: raise ValueError(f"Malformed *D_NET: {line}")
            total_d += 1
            cur = {"name": resolve(toks[1]), "conn": [], "cset": set(), "res": [], "bad": None, "sec": None}
        elif head == "*END":
            if in_par: in_par = False
            else: raise ValueError("Unexpected *END outside net block")
    if cur is not None or in_rnet or not has_spef or r_scale is None or total_d == 0:
        raise ValueError("Incomplete SPEF: missing header/units, no *D_NET, or unclosed net block")
    return nets, {"total_d": total_d, "r_scale": r_scale, "cap_omitted": cap_omitted, "losses": losses}

def diff_keys(a, b):
    return [str(k) for k in sorted(set(a) | set(b), key=str) if k not in a or k not in b or a[k] != b[k]]

def main():
    if len(sys.argv) < 2:
        print("Usage: spef_benchmark.py <local.spef> [budget]", file=sys.stderr); sys.exit(2)
    budget_arg = sys.argv[2] if len(sys.argv) > 2 else None
    valid, meta = parse_spef(sys.argv[1])
    eligible = [x for x in valid if MIN_N <= x["n"] <= MAX_N and MIN_P <= len(x["ports"]) <= MAX_P]
    for x in valid:
        if x["n"] < MIN_N: meta["losses"]["under_4_nodes"] += 1
        elif x["n"] > MAX_N: meta["losses"]["over_45_nodes"] += 1
        elif len(x["ports"]) > MAX_P: meta["losses"]["over_8_ports"] += 1
    selected = eligible
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(["net", "n", "m", "parallel", "ports", "cyc", "budget", "base_ms", "neon_ms", "opus_ms",
                "base_ok", "neon_ok", "opus_ok", "neon_eq_base", "opus_eq_base", "neon_eq_opus",
                "neon_acc", "neon_rej", "neon_fb", "opus_acc", "opus_rej", "opus_fb", "diff_keys", "remaining", "max_loss"])
    methods = [("base", reduce_dc), ("neon", neon), ("opus", opus)]
    tot_ms, ok_c, eq_c = Counter(), Counter(), Counter()
    tot_st = {"neon": Counter(), "opus": Counter()}
    for i, net in enumerate(selected):
        n, res, ports = net["n"], net["res"], net["ports"]
        m, p = len(res), len(ports)
        budget = Fraction(budget_arg or "0.01")
        times, outs, saved_st = {k: [] for k, _ in methods}, {}, {}
        for rep in range(REPEATS):
            sh = (i + rep) % 3
            for name, fn in methods[sh:] + methods[:sh]:
                t0 = time.perf_counter()
                if name == "base":
                    out, st = fn(n, list(res), [], list(ports), budget), None
                else:
                    st = {"accepted": 0, "rejected": 0, "fallback": 0}
                    out = fn(n, list(res), [], list(ports), budget, stats=st)
                times[name].append((time.perf_counter() - t0) * 1e3)
                if not isinstance(out, dict): raise TypeError(f"{name} returned {type(out).__name__}")
                if name not in outs: outs[name], saved_st[name] = out, st
                elif out != outs[name]: raise RuntimeError(f"Non-deterministic output for {name} on {net['name']}")
        med = {k: statistics.median(times[k]) for k in times}
        n_eq_b, o_eq_b, n_eq_o = outs["neon"] == outs["base"], outs["opus"] == outs["base"], outs["neon"] == outs["opus"]
        if not n_eq_b or not o_eq_b: raise AssertionError(net["name"])
        dk = sorted(set(diff_keys(outs["base"], outs["neon"])) | set(diff_keys(outs["base"], outs["opus"])))
        report = audit(n, res, [], ports, budget, outs["base"])
        oks = {k: bool(audit(n, list(res), [], list(ports), budget, outs[k])["ok"]) for k in outs}
        if not all(oks.values()): raise AssertionError(net["name"])
        for k in med: tot_ms[k] += med[k]; ok_c[k] += int(oks[k])
        eq_c["neon_eq_base"] += int(n_eq_b); eq_c["opus_eq_base"] += int(o_eq_b); eq_c["neon_eq_opus"] += int(n_eq_o)
        for k in ("neon", "opus"):
            for sk in ("accepted", "rejected", "fallback"): tot_st[k][sk] += saved_st[k][sk]
        w.writerow([net["name"], n, m, net["par"], p, m - n + 1, budget,
                    f"{med['base']:.4f}", f"{med['neon']:.4f}", f"{med['opus']:.4f}",
                    oks["base"], oks["neon"], oks["opus"], n_eq_b, o_eq_b, n_eq_o,
                    saved_st["neon"]["accepted"], saved_st["neon"]["rejected"], saved_st["neon"]["fallback"],
                    saved_st["opus"]["accepted"], saved_st["opus"]["rejected"], saved_st["opus"]["fallback"],
                    "|".join(dk), outs["base"]["n"], float(report["max_rel_error"])])
    print(f"# SPEF={sys.argv[1]} r_unit_ohm={meta['r_scale']} cap_omitted={meta['cap_omitted']} "
          f"d_nets={meta['total_d']} valid={len(valid)} eligible={len(eligible)} selected={len(selected)}", file=sys.stderr)
    print(f"# losses={dict(sorted(meta['losses'].items()))}", file=sys.stderr)
    print(f"# audit_ok={dict(ok_c)} dict_eq={dict(eq_c)} sum_med_ms={dict(tot_ms)}", file=sys.stderr)
    print(f"# stats_neon={dict(tot_st['neon'])} stats_opus={dict(tot_st['opus'])}", file=sys.stderr)
    print("# Notice: local bounded-sample DC benchmark only; no release claims.", file=sys.stderr)
    if not selected: sys.exit(2)

if __name__ == "__main__":
    main()
