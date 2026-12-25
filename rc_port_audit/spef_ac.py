"""Limited SPEF -> driving-point Z, for checking ngspice (stdlib only)."""
import math, re, struct
from fractions import Fraction as Q
UNITS = {"*C_UNIT": {"PF": Q(1, 10**12), "FF": Q(1, 10**15)}, "*R_UNIT": {"OHM": Q(1), "KOHM": Q(1000)}}

def need(ok, msg):
    if not ok: raise ValueError(msg)

def resolve(spef, token):
    if not token.startswith("*"): return token
    idx, sep, tail = token[1:].partition(spef["*DELIMITER"])
    need(idx in spef["names"] and bool(sep) == bool(tail), f"unresolved name {token}")
    return spef["names"][idx] + sep + tail

def read_spef(path):
    spef, net, section = {"names": {}, "nets": {}}, None, None
    with open(path, encoding="utf-8") as fh:
        for no, line in enumerate(fh, 1):
            t = re.split(r"(?:^|\s)//", line)[0].split()
            if not t: continue
            key = t[0]
            try:
                if key in UNITS:
                    need(len(t) == 3 and Q(t[1]) > 0 and t[2].upper() in UNITS[key], f"bad unit {t}")
                    spef[key] = Q(t[1]) * UNITS[key][t[2].upper()]
                elif key == "*DELIMITER": spef[key] = t[1]
                elif key == "*NAME_MAP": section = "names"
                elif key == "*D_NET":
                    name = resolve(spef, t[1])
                    need(net is None and name not in spef["nets"], "unclosed or duplicate net")
                    net = spef["nets"][name] = {"total": t[2], "*CONN": [], "*CAP": [], "*RES": [], "*INDUC": []}
                    section = None
                elif key == "*END":
                    if net: net["closed"] = True
                    net = section = None
                elif net and key in net: section = key
                elif net and section: net[section].append(t)
                elif section == "names" and re.fullmatch(r"\*\d+", key):
                    need(len(t) == 2 and key[1:] not in spef["names"], "bad name-map entry")
                    spef["names"][key[1:]] = t[1]
                elif key.startswith("*"): section = None
            except (ValueError, IndexError, KeyError) as e: raise ValueError(f"{path}:{no}: {e}") from e
    need({"*DELIMITER", *UNITS} <= spef.keys(), "missing delimiter or units")
    return spef

def build(spef, net, drive, load, r_load=50, mapping=None, total_rtol=1e-3):
    """Exact (n, resistors, capacitors, ids): ground 0, drive 1, load resistor last."""
    name = lambda x: resolve(spef, x)
    rec = spef["nets"].get(name(net), {})
    need(rec.get("closed") and rec["*RES"] and not rec["*INDUC"], f"{net}: missing, truncated, no *RES or inductive")
    raw = [(name(u), name(v), Q(r) * spef["*R_UNIT"]) for _, u, v, r in rec["*RES"]]
    need(min(r for *_, r in raw) >= 0 and Q(r_load) > 0, "negative resistor or bad load")
    order = sorted({x for u, v, _ in raw for x in (u, v)})
    group = {x: x for x in order}
    for u, v, r in raw:
        if r == 0: group = {x: group[v] if g == group[u] else g for x, g in group.items()}
    label = {x: i for i, x in enumerate(order)}
    if mapping is not None:
        m = {int(k): c for k, c in (mapping.items() if hasattr(mapping, "items") else enumerate(mapping))}
        need(sorted(m) == list(range(len(order))), "mapping must cover every ordinal")
        label = {x: m[i] for x, i in label.items()}
        need(len({(group[x], label[x]) for x in order}) == len(set(group.values())) == len(set(label.values())),
             "mapping differs from zero-ohm contraction")
    def pick(sel):
        hits = {group[x] for x in order if (x == name(sel) if isinstance(sel, str) else label[x] == sel)}
        need(len(hits) == 1, f"terminal {sel!r} not found")
        return hits.pop()
    first, last = pick(drive), pick(load)
    num = {g: i for i, g in enumerate([first] + sorted(set(group.values()) - {first}), 1)}
    ids, n = {x: num[group[x]] for x in order}, len(num)
    res = [(ids[u], ids[v], r) for u, v, r in raw if ids[u] != ids[v]] + [(num[last], 0, Q(r_load))]
    own = set(order) | {name(t[1]) for t in rec["*CONN"] if t[0] in ("*P", "*I")}
    own |= {name(t[1]) for t in rec["*CAP"] if len(t) == 3}
    caps, total, want = [], Q(0), Q(rec["total"]) * spef["*C_UNIT"]
    for t in rec["*CAP"]:
        c, mine = Q(t[-1]) * spef["*C_UNIT"], [x for x in map(name, t[1:-1]) if x in own]
        need(len(t) in (3, 4) and c >= 0 and mine and (c == 0 or all(x in ids for x in mine)), f"bad capacitor {t}")
        total += c
        a, b = ([ids.get(x, 0) for x in mine] + [0])[:2]
        if c and a != b: caps.append((a, b, c))
    need(total_rtol is None or abs(total - want) <= Q(total_rtol) * max(total, want), "*CAP sum != *D_NET total")
    return n, res, caps, ids

def driving_point(n, res, caps, s):
    """Z at node 1 for 1 A in; s = complex(0, 2*pi*Hz), or a Fraction for exact arithmetic."""
    conv = Q if isinstance(s, Q) else float
    A = [[s * 0] * (n + 1) for _ in range(n)]  # node a -> index n-a, so the drive is eliminated last
    A[n-1][n] += 1
    for u, v, y in [(u, v, 1 / conv(r)) for u, v, r in res] + [(u, v, s * conv(c)) for u, v, c in caps]:
        for a, b in ((u, v), (v, u)):
            if a: A[n-a][n-a] += y
            if a and b: A[n-a][n-b] -= y
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(A[i][k]))
        need(A[p][k] != 0, "singular nodal matrix (floating island?)")
        A[k], A[p] = A[p], A[k]
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            if f: A[i] = [x - f * y for x, y in zip(A[i], A[k])]
    return A[n-1][n] / A[n-1][n-1]

def reference(spef, net, drive, load, freqs_hz, r_load=50, mapping=None):
    n, res, caps, _ = build(spef, net, drive, load, r_load, mapping)
    need(all(math.isfinite(f) and f >= 0 for f in freqs_hz), "frequencies must be finite and >= 0 Hz")
    return [driving_point(n, res, caps, complex(0, 2 * math.pi * f)) for f in freqs_hz]

def dc_exact(n, res):
    """Exact Z(0), checked against r_load + Reff(drive, load) found by grounding the load node."""
    z, (far, _, r_load) = driving_point(n, res, [], Q(0)), res[-1]
    f = lambda x: 0 if x == far else x - (x > far)
    reff = 0 if far == 1 else driving_point(n - 1, [(f(u), f(v), r) for u, v, r in res[:-1]], [], Q(0))
    need(z == r_load + reff, "exact DC identity failed")
    return z

def read_raw(path, vector):
    """[(Hz, complex)] from a single-plot complex ngspice raw file, ASCII or little-endian binary."""
    with open(path, "rb") as fh: parts = re.split(rb"^(Binary|Values):[ \t]*\r?\n", fh.read(), maxsplit=1, flags=re.M)
    lines = [x.strip().lower() for x in parts[0].decode("latin-1").splitlines()]
    info = dict(x.split(":", 1) for x in lines if ":" in x)
    nv, npt = int(info["no. variables"]), int(info["no. points"])
    names = [x.split()[1] for x in lines[lines.index("variables:") + 1:] if x]
    need("complex" in info["flags"] and len(names) == nv and names[0] == "frequency", "not a complex AC plot")
    if parts[1] == b"Binary": cells = [complex(*p) for p in struct.iter_unpack("<2d", parts[2])]
    else: cells = [complex(*map(float, x.split(b","))) for i, x in enumerate(parts[2].split()) if i % (nv + 1)]
    need(len(cells) == nv * npt, "truncated data or more than one plot")
    return [(cells[i].real, cells[i + names.index(vector.lower())]) for i in range(0, nv * npt, nv)]

def compare(samples, freqs_hz, refs, rtol=1e-7, im_rtol=1e-5):
    """(passed, rows); each row is (Hz, reference, ngspice, |dZ|/|Z|, relative Im error)."""
    need(len(samples) == len(freqs_hz) == len(refs) > 0 and all(
        abs(a - f) <= 1e-8 * f for (a, _), f in zip(samples, freqs_hz)), "frequency grid mismatch")
    rows = [(f, r, z, abs(z - r) / abs(r), abs(z.imag - r.imag) / (abs(r.imag) or abs(r)))
            for (_, z), f, r in zip(samples, freqs_hz, refs)]
    return all(x[3] <= rtol and x[4] <= im_rtol for x in rows), rows
