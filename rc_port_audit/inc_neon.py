"""Exact fraction-free incremental DC reduction matching reducer.reduce_dc."""
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
import math, random, unittest
from .reducer import _edges, _node, _number, _require_connected, reduce_dc

def _bareiss_adjugate(mat):
    m, prev = len(mat), 1
    for k in range(m):
        piv, row_k = mat[k][k], mat[k]
        for i in range(m):
            if i == k:
                continue
            row_i, fac = mat[i], mat[i][k]
            if fac or piv != prev:
                for j in range(m):
                    if j != k:
                        row_i[j] = (piv * row_i[j] - fac * row_k[j]) // prev
            row_i[k] = -fac
        row_k[k], prev = prev, piv
    return mat, prev

def _pair_num(mat, ip, iq):
    if ip < 0:
        return mat[iq][iq]
    return mat[ip][ip] if iq < 0 else mat[ip][ip] + mat[iq][iq] - 2 * mat[ip][iq]

def reduce_incremental(n, resistors, capacitors, ports, budget):
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an int of at least 2")
    res, cap = _edges(resistors, n, "resistors"), _edges(capacitors, n, "capacitors")
    if not isinstance(ports, (list, tuple)):
        raise ValueError("expected list or tuple of ports")
    ports = [_node(p, n, "ports") for p in ports]
    protected = set(ports)
    if len(ports) < 2 or len(protected) != len(ports):
        raise ValueError("ports must contain at least two distinct nodes")
    limit = _number(budget, "budget")
    if not 0 <= limit < 1:
        raise ValueError("budget must be in [0, 1)")
    _require_connected(n, res)
    k, cur = len(ports), n - 1
    node_at = list(ports[1:]) + [x for x in range(n) if x not in protected]
    pos = [-1] * n
    for idx, node in enumerate(node_at):
        pos[node] = idx
    s_den = math.lcm(*(e[3].numerator for e in res))
    s_num = math.gcd(*(e[3].denominator for e in res))
    scale = Fraction(s_den, s_num)
    mat = [[0] * cur for _ in range(cur)]
    for u, v, _, ohms in res:
        g = (s_den // ohms.numerator) * (ohms.denominator // s_num)
        iu, iv = pos[u], pos[v]
        if iu >= 0:
            mat[iu][iu] += g
            if iv >= 0:
                mat[iu][iv] = mat[iv][iu] = mat[iu][iv] - g
        if iv >= 0:
            mat[iv][iv] += g
    mat, det = _bareiss_adjugate(mat)
    pairs = list(combinations(sorted(ports), 2))
    p_idx = [(pos[p], pos[q]) for p, q in pairs]
    b_vals = [_pair_num(mat, ip, iq) for ip, iq in p_idx]
    before = {p: scale * Fraction(b, det) for p, b in zip(pairs, b_vals)}
    kf = 1 - limit
    r_den, thresh = kf.denominator * det, [kf.numerator * b for b in b_vals]
    g_req = math.gcd(r_den, *thresh)
    r_den, thresh = r_den // g_req, [t // g_req for t in thresh]
    slack = [r_den * b - t * det for b, t in zip(b_vals, thresh)]
    label, history = list(range(n)), []
    for u, v, _, _ in sorted(res, key=lambda edge: edge[3]):
        if cur == k - 1:
            break
        a, b = label[u], label[v]
        if a == b or (a in protected and b in protected):
            continue
        keep, drop = (b, a) if b in protected else (a, b)
        ia, ib = pos[keep], pos[drop]
        row_b = mat[ib]
        if ia < 0:
            s, wp = row_b[ib], row_b[:k - 1] + [0]
        else:
            row_a = mat[ia]
            s = row_a[ia] + row_b[ib] - 2 * row_a[ib]
            wp = [row_a[i] - row_b[i] for i in range(k - 1)] + [0]
        if any(dw and r_den * dw * dw > s * slack[i]
               for i, (ip, iq) in enumerate(p_idx) for dw in (wp[ip] - wp[iq],)):
            continue
        history.append((u, v))
        label = [keep if x == drop else x for x in label]
        w = list(row_b) if ia < 0 else [x - y for x, y in zip(row_a, row_b)]
        last = cur - 1
        if ib != last:
            mat[ib], w[ib], moved = mat[last], w[last], node_at[last]
            node_at[ib], pos[moved] = moved, ib
            for r in mat[:last]:
                r[ib] = r[last]
        del mat[last], w[last], node_at[last]
        for r in mat:
            r.pop()
        cur = last
        for i in range(cur):
            row_i, wi = mat[i], w[i]
            for j in range(i, cur):
                row_i[j] = mat[j][i] = (s * row_i[j] - wi * w[j]) // det
        det = s
        slack = [r_den * _pair_num(mat, ip, iq) - t * det for (ip, iq), t in zip(p_idx, thresh)]
    after = {p: scale * Fraction(_pair_num(mat, ip, iq), det) for p, (ip, iq) in zip(pairs, p_idx)}
    new_id = {p: i for i, p in enumerate(ports)}
    for x in label:
        new_id.setdefault(x, len(new_id))
    mapping = [new_id[x] for x in label]
    rewire = lambda es: [(mapping[u], mapping[v], val) for u, v, val, _ in es if mapping[u] != mapping[v]]
    return {"n": len(new_id), "resistors": rewire(res), "capacitors": rewire(cap),
            "ports": [mapping[p] for p in ports], "mapping": mapping,
            "before": before, "after": after, "history": history}

class IncrementalTests(unittest.TestCase):
    def _check(self, n, res, cap, ports, budget):
        self.assertEqual(reduce_incremental(n, res, cap, ports, budget), reduce_dc(n, res, cap, ports, budget))

    def test_edge_cases(self):
        self._check(2, [(0, 1, 0.1), (0, 1, "0.2")], [(0, 1, 5)], [1, 0], 0)
        br = [(0, 1, 2), (0, 2, 2), (1, 3, 2), (2, 3, 2), (1, 2, 1), (3, 4, 1)]
        self._check(5, br, [(1, 2, 3), (3, 4, Decimal("0.5"))], [0, 3], 0)
        self._check(3, [(0, 1, 1), (1, 2, 1)], [], [0, 2], Fraction(1, 2))
        self._check(3, [(0, 1, 1), (1, 2, 1)], [], [0, 2], Fraction(499, 1000))
        self._check(4, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 0, 1)], [], [3, 0, 2], 0.5)

    def test_random_differential(self):
        rng = random.Random(2026)
        vals = [1, 2, 3, 0.1, "0.25", Decimal("1.5"), Fraction(3, 7)]
        for _ in range(35):
            n = rng.randint(2, 9)
            res = [(i, rng.randrange(i), rng.choice(vals)) for i in range(1, n)]
            res += [(*rng.sample(range(n), 2), rng.choice(vals)) for _ in range(rng.randint(0, n + 2))]
            cap = [(*rng.sample(range(n), 2), rng.choice(vals)) for _ in range(rng.randint(0, n))]
            ports = rng.sample(range(n), rng.randint(2, min(5, n)))
            budget = rng.choice([0, Fraction(1, 10), 0.25, Fraction(2, 3), "0.9"])
            self._check(n, res, cap, ports, budget)

    def test_validation(self):
        for args in [(1, [(0, 0, 1)], [], [0], 0), (3, [(0, 1, 1)], [], [0, 2], 0),
                     (3, [(0, 1, 1), (1, 2, 1)], [], [0, 0], 0), (2, [(0, 1, 1)], [], [0, 1], 1),
                     (2, [(0, 1, -1)], [], [0, 1], 0)]:
            self.assertRaises(ValueError, reduce_dc, *args)
            self.assertRaises(ValueError, reduce_incremental, *args)
