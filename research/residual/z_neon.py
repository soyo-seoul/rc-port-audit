from fractions import Fraction
from math import isqrt, frexp, ldexp, isfinite
import heapq


def _isqrt_c(n):
    return 0 if n <= 0 else isqrt(n - 1) + 1


def _cdiv(a, b):
    return -((-a) // b)


def _f2fix(v, B):
    if not isfinite(v) or v == 0.0:
        return 0
    m, e = frexp(v)
    mi = int(round(m * (1 << 53)))
    sh = e - 53 + B
    return mi << sh if sh >= 0 else mi >> (-sh)


def _fix2f(x, B):
    if x == 0:
        return 0.0
    bl = x.bit_length()
    if bl > 60:
        sh = bl - 60
        return ldexp(float(x >> sh), sh - B)
    return ldexp(float(x), -B)


def _fexp(f):
    return f.numerator.bit_length() - f.denominator.bit_length()


def _parse_net(net, ports):
    n, res, caps = net
    if not isinstance(n, int) or n < 0:
        return None, "Invalid node count"
    if len(set(ports)) != len(ports) or any(not (1 <= u <= n) for u in ports):
        return None, "Invalid port list"
    edges = {}
    g_gnd = [Fraction(0)] * (n + 1)
    for e in res:
        i, j, R = e
        R = Fraction(R)
        if R <= 0 or i == j or not (0 <= i <= n and 0 <= j <= n):
            return None, "Invalid resistor"
        g = Fraction(1) / R
        if i == 0:
            g_gnd[j] += g
        elif j == 0:
            g_gnd[i] += g
        else:
            k = (i, j) if i < j else (j, i)
            edges[k] = edges.get(k, Fraction(0)) + g
    c_node = [Fraction(0)] * (n + 1)
    for c in caps:
        i, j, C = c
        C = Fraction(C)
        if C < 0 or not (0 <= i <= n and 0 <= j <= n):
            return None, "Invalid capacitor"
        if i != 0 and j != 0:
            return None, "Floating capacitor not allowed"
        u = i if j == 0 else j
        if u != 0:
            c_node[u] += C
    adj = [[] for _ in range(n + 1)]
    for (i, j), g in edges.items():
        adj[i].append((j, g))
        adj[j].append((i, g))
    vis = [0] * (n + 1)
    for s in range(1, n + 1):
        if vis[s]:
            continue
        vis[s] = 1
        stk = [(s, 0)]
        gnd = False
        while stk:
            u, par = stk.pop()
            if g_gnd[u] > 0:
                gnd = True
            for v, _ in adj[u]:
                if v == par:
                    continue
                if vis[v]:
                    return None, "Resistor cycle among non-ground nodes"
                vis[v] = 1
                stk.append((v, u))
        if not gnd:
            return None, "Ungrounded resistor component"
    return (n, adj, g_gnd, c_node), None


class _Ctx:
    def __init__(self, B):
        self.B = B
        self.S = 1 << B
        self.M = self.S - 1
        self.S2 = 1 << (2 * B)
        self.M2 = self.S2 - 1
        self.ZERO = (0, 0, 0)
        self.ONE = (self.S, 0, 0)

    def fr2iv(self, f):
        t = f.numerator << self.B
        d = f.denominator
        lo = t // d
        hi = lo if t % d == 0 else lo + 1
        return lo, hi

    def fr2b(self, f):
        t = f.numerator << self.B
        d = f.denominator
        lo = t // d
        return (lo, 0, 0 if t % d == 0 else 1)

    def rlo(self, a, b):
        return (a * b) >> self.B

    def rhi(self, a, b):
        return (a * b + self.M) >> self.B

    def r2hi(self, a, b, c):
        return (a * b * c + self.M2) >> (2 * self.B)

    def dhi(self, a, b):
        return ((a << self.B) + b - 1) // b

    def badd(self, a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

    def bsub(self, a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] + b[2])

    def bmul(self, a, b):
        x1, y1, r1 = a
        x2, y2, r2 = b
        x = (x1 * x2 - y1 * y2) >> self.B
        y = (x1 * y2 + y1 * x2) >> self.B
        if r1 or r2:
            m1 = _isqrt_c(x1 * x1 + y1 * y1)
            m2 = _isqrt_c(x2 * x2 + y2 * y2)
            r = ((m1 * r2 + m2 * r1 + r1 * r2 + self.M) >> self.B) + 2
        else:
            r = 2
        return (x, y, r)

    def bdiv(self, a, b):
        x1, y1, r1 = a
        x2, y2, r2 = b
        n2 = x2 * x2 + y2 * y2
        dlo = isqrt(n2) - r2
        if dlo <= 0:
            return None
        x = ((x1 * x2 + y1 * y2) << self.B) // n2
        y = ((y1 * x2 - x1 * y2) << self.B) // n2
        mq = _isqrt_c(x * x + y * y) + 2
        r = ((r1 << self.B) + mq * r2 + dlo - 1) // dlo + 2
        return (x, y, r)

    def abs_hi(self, a):
        return _isqrt_c(a[0] * a[0] + a[1] * a[1]) + a[2]

    def abs_lo(self, a):
        v = isqrt(a[0] * a[0] + a[1] * a[1]) - a[2]
        return v if v > 0 else 0

    def mat_mul(self, A, B):
        p = len(A)
        mA = [[_isqrt_c(x * x + y * y) for x, y, _ in row] for row in A]
        mB = [[_isqrt_c(x * x + y * y) for x, y, _ in row] for row in B]
        Sh = self.B
        M = self.M
        out = []
        for i in range(p):
            Ai = A[i]
            mAi = mA[i]
            row = []
            for j in range(p):
                sx = sy = sr = 0
                for k in range(p):
                    x1, y1, r1 = Ai[k]
                    x2, y2, r2 = B[k][j]
                    sx += x1 * x2 - y1 * y2
                    sy += x1 * y2 + y1 * x2
                    if r1 or r2:
                        sr += mAi[k] * r2 + mB[k][j] * r1 + r1 * r2
                row.append((sx >> Sh, sy >> Sh, ((sr + M) >> Sh) + 2))
            out.append(row)
        return out

    def mat_ct(self, A):
        p = len(A)
        return [[(A[j][i][0], -A[j][i][1], A[j][i][2]) for j in range(p)] for i in range(p)]

    def mat_add(self, A, B, sgn=1):
        p = len(A)
        if sgn == 1:
            return [[(A[i][j][0] + B[i][j][0], A[i][j][1] + B[i][j][1], A[i][j][2] + B[i][j][2]) for j in range(p)] for i in range(p)]
        return [[(A[i][j][0] - B[i][j][0], A[i][j][1] - B[i][j][1], A[i][j][2] + B[i][j][2]) for j in range(p)] for i in range(p)]

    def mat_scale(self, h, A):
        Sh = self.B
        M = self.M
        return [[((x * h) >> Sh, (y * h) >> Sh, ((r * h + M) >> Sh) + 2) for x, y, r in row] for row in A]

    def row_hi(self, A):
        return max(sum(self.abs_hi(z) for z in row) for row in A)

    def schur_hi(self, A):
        p = len(A)
        cs = [0] * p
        rm = 0
        for row in A:
            rs = 0
            for j, z in enumerate(row):
                v = self.abs_hi(z)
                rs += v
                cs[j] += v
            if rs > rm:
                rm = rs
        return _isqrt_c(rm * max(cs))

    def frob_hi(self, A):
        s = 0
        for row in A:
            for z in row:
                v = self.abs_hi(z)
                s += v * v
        return _isqrt_c(s)

    def rmat_mul(self, A, B):
        p = len(A)
        Sh = self.B
        M = self.M
        return [[(sum(A[i][k] * B[k][j] for k in range(p)) + M) >> Sh for j in range(p)] for i in range(p)]

    def rschur(self, A):
        p = len(A)
        cs = [0] * p
        rm = 0
        for row in A:
            rs = sum(row)
            if rs > rm:
                rm = rs
            for j, v in enumerate(row):
                cs[j] += v
        return _isqrt_c(rm * max(cs))

    def inv_f64(self, Y):
        p = len(Y)
        B = self.B
        M = [[complex(_fix2f(x, B), _fix2f(y, B)) for x, y, _ in row] + [1.0 + 0j if i == j else 0j for j in range(p)] for i, row in enumerate(Y)]
        for col in range(p):
            piv = max(range(col, p), key=lambda r: abs(M[r][col]))
            pv = M[piv][col]
            if pv == 0j or not isfinite(abs(pv)):
                return None
            if piv != col:
                M[col], M[piv] = M[piv], M[col]
            invp = 1.0 / pv
            rowc = M[col]
            for j in range(col, 2 * p):
                rowc[j] *= invp
            for r in range(p):
                if r != col and M[r][col] != 0j:
                    f = M[r][col]
                    rowr = M[r]
                    for j in range(col, 2 * p):
                        rowr[j] -= f * rowc[j]
        return [[(_f2fix(M[i][p + j].real, B), _f2fix(M[i][p + j].imag, B), 0) for j in range(p)] for i in range(p)]

    def inv_fix(self, Y):
        p = len(Y)
        B = self.B
        S = self.S
        M = [[(x, y) for x, y, _ in row] + [(S, 0) if i == j else (0, 0) for j in range(p)] for i, row in enumerate(Y)]
        for col in range(p):
            piv = max(range(col, p), key=lambda r: M[r][col][0] ** 2 + M[r][col][1] ** 2)
            px, py = M[piv][col]
            n2 = px * px + py * py
            if n2 == 0:
                return None
            if piv != col:
                M[col], M[piv] = M[piv], M[col]
            rowc = M[col]
            for j in range(col, 2 * p):
                ax, ay = rowc[j]
                rowc[j] = (((ax * px + ay * py) << B) // n2, ((ay * px - ax * py) << B) // n2)
            for r in range(p):
                if r != col:
                    fx, fy = M[r][col]
                    if fx or fy:
                        rowr = M[r]
                        for j in range(col, 2 * p):
                            cx, cy = rowc[j]
                            rowr[j] = (rowr[j][0] - ((fx * cx - fy * cy) >> B), rowr[j][1] - ((fx * cy + fy * cx) >> B))
        return [[(M[i][p + j][0], M[i][p + j][1], 0) for j in range(p)] for i in range(p)]

    def cert_inv(self, Y):
        p = len(Y)
        for fn in (self.inv_f64, self.inv_fix):
            try:
                R = fn(Y)
            except ArithmeticError:
                continue
            if R is None:
                continue
            RY = self.mat_mul(R, Y)
            F = [[((self.S - RY[i][j][0], -RY[i][j][1], RY[i][j][2]) if i == j else (-RY[i][j][0], -RY[i][j][1], RY[i][j][2])) for j in range(p)] for i in range(p)]
            al = self.row_hi(F)
            if al < self.S // 4:
                return R, al
            if fn == self.inv_fix and al < self.S:
                return R, al
        return None

    def solve_cert(self, R, al, Bmat):
        p = len(R)
        X = self.mat_mul(R, Bmat)
        den = self.S - al
        for j in range(p):
            cm = max(self.abs_hi(X[i][j]) for i in range(p))
            err = _cdiv(al * cm, den)
            for i in range(p):
                x, y, r = X[i][j]
                X[i][j] = (x, y, r + err)
        return X

    def zb_cert(self, R, al):
        p = len(R)
        den = self.S - al
        out = [[None] * p for _ in range(p)]
        for j in range(p):
            cm = max(_isqrt_c(R[i][j][0] ** 2 + R[i][j][1] ** 2) for i in range(p))
            err = _cdiv(al * cm, den)
            for i in range(p):
                out[i][j] = (R[i][j][0], R[i][j][1], err)
        return out

    def spec_upper(self, A, target):
        s = min(self.schur_hi(A), self.frob_hi(A))
        if target is None or s <= target:
            return s
        p = len(A)
        G = self.mat_mul(self.mat_ct(A), A)
        s = min(s, _isqrt_c(self.row_hi(G) << self.B))
        if s <= target:
            return s
        B = self.B
        Gf = [[complex(_fix2f(x, B), _fix2f(y, B)) for x, y, _ in row] for row in G]
        v = [1.0 + 0j] * p
        lam = 0.0
        for _ in range(18):
            w = [sum(Gf[i][j] * v[j] for j in range(p)) for i in range(p)]
            nm = sum(abs(z) ** 2 for z in w) ** 0.5
            if nm == 0.0 or not isfinite(nm):
                return s
            v = [z / nm for z in w]
            lam = nm
        est = _f2fix((lam ** 0.5) * 1.02, B) + 4
        mu = min(target, est) if est < target else target
        if mu <= 0:
            return s
        m2 = (mu * mu) >> B
        H = [[((m2 - G[i][j][0], -G[i][j][1], G[i][j][2]) if i == j else (-G[i][j][0], -G[i][j][1], G[i][j][2])) for j in range(p)] for i in range(p)]
        L = [[0j] * p for _ in range(p)]
        for i in range(p):
            for j in range(i + 1):
                sv = complex(_fix2f(H[i][j][0], B), _fix2f(H[i][j][1], B))
                for k in range(j):
                    sv -= L[i][k] * L[j][k].conjugate()
                if i == j:
                    if sv.real <= 0.0 or not isfinite(sv.real):
                        return s
                    L[i][i] = complex(sv.real ** 0.5, 0.0)
                else:
                    L[i][j] = sv / L[j][j]
        Tf = [[0j] * p for _ in range(p)]
        for k in range(p):
            Tf[k][k] = 1.0 / L[k][k]
            for i in range(k + 1, p):
                Tf[i][k] = -sum(L[i][m] * Tf[m][k] for m in range(k, i)) / L[i][i]
        T = [[(_f2fix(z.real, B), _f2fix(z.imag, B), 0) for z in row] for row in Tf]
        W = self.mat_mul(self.mat_mul(T, H), self.mat_ct(T))
        for i in range(p):
            off = sum(self.abs_hi(W[i][j]) for j in range(p) if j != i)
            if W[i][i][0] - W[i][i][2] <= off:
                return s
        return min(s, mu)

    def fail_witness(self, E0, tol_f):
        p = len(E0)
        B = self.B
        Ef = [[complex(_fix2f(x, B), _fix2f(y, B)) for x, y, _ in row] for row in E0]
        cands = []
        v = [1.0 + 0j] * p
        for _ in range(18):
            w = [sum(Ef[i][j] * v[j] for j in range(p)) for i in range(p)]
            u = [sum(Ef[i][j].conjugate() * w[i] for i in range(p)) for j in range(p)]
            nm = sum(abs(z) ** 2 for z in u) ** 0.5
            if nm == 0.0 or not isfinite(nm):
                break
            v = [z / nm for z in u]
        cands.append([(_f2fix(z.real, B), _f2fix(z.imag, B)) for z in v])
        bi = max(range(p), key=lambda j: sum(self.abs_hi(E0[i][j]) for i in range(p)))
        cands.append([(self.S, 0) if j == bi else (0, 0) for j in range(p)])
        tn2, td2 = tol_f.numerator ** 2, tol_f.denominator ** 2
        for vc in cands:
            den = sum(x * x + y * y for x, y in vc)
            if den == 0:
                continue
            mv = [_isqrt_c(x * x + y * y) for x, y in vc]
            num = 0
            for i in range(p):
                sx = sy = sr = 0
                for j in range(p):
                    x1, y1, r1 = E0[i][j]
                    x2, y2 = vc[j]
                    sx += x1 * x2 - y1 * y2
                    sy += x1 * y2 + y1 * x2
                    if r1:
                        sr += mv[j] * r1
                lo = self.abs_lo((sx >> B, sy >> B, ((sr + self.M) >> B) + 2))
                num += lo * lo
            if num * td2 > den * tn2:
                return dict(vector=vc, lower_squared=Fraction(num,den))
        return None


def _build_model(parsed, ports, ctx, g_sh, c_sh):
    n, adj, g_gnd, c_node = parsed
    p = len(ports)
    pidx = [-1] * (n + 1)
    for k, u in enumerate(ports):
        pidx[u] = k
    Gpp = [[Fraction(0)] * p for _ in range(p)]
    Cpp_f = [c_node[u] * c_sh for u in ports]
    for k, u in enumerate(ports):
        Gpp[k][k] += g_gnd[u] * g_sh
    port_adj = [[] for _ in range(n + 1)]
    int_adj = [[] for _ in range(n + 1)]
    for u in range(1, n + 1):
        ku = pidx[u]
        for v, g in adj[u]:
            if u > v:
                continue
            gs = g * g_sh
            kv = pidx[v]
            if ku >= 0 and kv >= 0:
                Gpp[ku][ku] += gs
                Gpp[kv][kv] += gs
                Gpp[ku][kv] -= gs
                Gpp[kv][ku] -= gs
            elif ku >= 0:
                port_adj[v].append((ku, gs))
            elif kv >= 0:
                port_adj[u].append((kv, gs))
            else:
                int_adj[u].append((v, gs))
                int_adj[v].append((u, gs))
    vis = [0] * (n + 1)
    comps = []
    for s in range(1, n + 1):
        if pidx[s] >= 0 or vis[s]:
            continue
        vis[s] = 1
        q = [s]
        nodes = []
        pts = []
        while q:
            u = q.pop()
            nodes.append(u)
            for k, gs in port_adj[u]:
                pts.append((u, k, gs))
            for v, _ in int_adj[u]:
                if not vis[v]:
                    vis[v] = 1
                    q.append(v)
        if not pts:
            continue
        root = pts[0][0]
        par = {root: 0}
        pg = {}
        order = [root]
        idx = 0
        while idx < len(order):
            u = order[idx]
            idx += 1
            for v, gs in int_adj[u]:
                if v not in par:
                    par[v] = u
                    pg[v] = gs
                    order.append(v)
        m = len(order)
        loc = {u: i for i, u in enumerate(order)}
        p_loc = [-1] * m
        pg_b = [None] * m
        pg_lo = [0] * m
        pg_hi = [0] * m
        gdiag = [0] * m
        for i in range(1, m):
            u = order[i]
            p_loc[i] = loc[par[u]]
            gs = pg[u]
            pg_b[i] = ctx.fr2b(gs)
            lo, hi = ctx.fr2iv(gs)
            pg_lo[i], pg_hi[i] = lo, hi
            gdiag[i] += hi
            gdiag[p_loc[i]] += hi
        gsh_f = [g_gnd[u] * g_sh for u in order]
        is_pend = len(pts) == 1
        pend_info = None
        if is_pend:
            u0, k0, g0 = pts[0]
            lo0, hi0 = ctx.fr2iv(g0)
            gdiag[0] += hi0
            pend_info = (k0, ctx.fr2b(g0), lo0, hi0)
        else:
            for u0, k0, g0 in pts:
                Gpp[k0][k0] += g0
                gsh_f[loc[u0]] += g0
        gsh_b = [ctx.fr2b(x) for x in gsh_f]
        gsh_lo = [0] * m
        gsh_hi = [0] * m
        for i, x in enumerate(gsh_f):
            lo, hi = ctx.fr2iv(x)
            gsh_lo[i], gsh_hi[i] = lo, hi
            gdiag[i] += hi
        c_b = [ctx.fr2b(c_node[u] * c_sh) for u in order]
        c_lo = [0] * m
        c_hi = [0] * m
        for i, u in enumerate(order):
            c_lo[i], c_hi[i] = ctx.fr2iv(c_node[u] * c_sh)
        in_core = [False] * m
        for u0, _, _ in pts:
            in_core[loc[u0]] = True
        for i in range(m - 1, 0, -1):
            if in_core[i]:
                in_core[p_loc[i]] = True
        if is_pend:
            comps.append((True, m, p_loc, pg_b, pg_lo, pg_hi, gsh_b, gsh_lo, gsh_hi, gdiag, c_b, c_lo, c_hi, in_core, pend_info))
            continue
        ch_cnt = [0] * m
        for i in range(1, m):
            if in_core[i]:
                ch_cnt[p_loc[i]] += 1
        is_key = [False] * m
        for u0, _, _ in pts:
            is_key[loc[u0]] = True
        for i in range(m):
            if ch_cnt[i] >= 2:
                is_key[i] = True
        k_nodes = [i for i in range(m) if is_key[i]]
        k_id = {u: i for i, u in enumerate(k_nodes)}
        mk = len(k_nodes)
        k_par = [-1] * mk
        k_chain = [[] for _ in range(mk)]
        for ki in range(1, mk):
            u = k_nodes[ki]
            v = p_loc[u]
            ch = []
            while not is_key[v]:
                ch.append(v)
                v = p_loc[v]
            k_par[ki] = k_id[v]
            k_chain[ki] = ch
        p_map = [(k0, k_id[loc[u0]], ctx.fr2b(g0)) for u0, k0, g0 in pts]
        comps.append((False, m, p_loc, pg_b, pg_lo, pg_hi, gsh_b, gsh_lo, gsh_hi, gdiag, c_b, c_lo, c_hi, in_core, (mk, k_nodes, k_par, k_chain, p_map)))
    Gpp_b = [[ctx.fr2b(Gpp[i][j]) for j in range(p)] for i in range(p)]
    Cpp_b = [ctx.fr2b(x) for x in Cpp_f]
    cmin = min(ctx.fr2iv(x)[0] for x in Cpp_f) if Cpp_f else 0
    return (p, Gpp_b, Cpp_b, cmin, comps)


def _eval_net(model, ctx, w0, l_fl):
    p, Gpp_b, Cpp_b, _, comps = model
    Z = ctx.ZERO
    O = ctx.ONE
    S = ctx.S
    Y = [[Gpp_b[i][j] for j in range(p)] for i in range(p)]
    Yp = [[Z] * p for _ in range(p)]
    M = [[0] * p for _ in range(p)]
    for k in range(p):
        c = Cpp_b[k]
        wc = ctx.bmul((w0, 0, 0), c)
        Y[k][k] = ctx.badd(Y[k][k], (-wc[1], wc[0], wc[2]))
        Yp[k][k] = (-c[1], c[0], c[2])
    wb = (w0, 0, 0)
    for comp in comps:
        is_pend, m, p_loc, pg_b, pg_lo, pg_hi, gsh_b, gsh_lo, gsh_hi, gdiag, c_b, c_lo, c_hi, in_core, extra = comp
        Yd = [None] * m
        Ceff = [c_b[i] for i in range(m)]
        Klo = [0] * m
        Khi = [0] * m
        W = [c_hi[i] for i in range(m)]
        Q = [0] * m
        for i in range(m):
            wc = ctx.bmul(wb, c_b[i])
            Yd[i] = ctx.badd(gsh_b[i], (-wc[1], wc[0], wc[2]))
            lc = ctx.rlo(l_fl, c_lo[i])
            gd = gdiag[i]
            dl = isqrt(gd * gd + lc * lc) - gd
            Klo[i] = gsh_lo[i] + dl
            Khi[i] = gsh_hi[i] + dl
        for i in range(m - 1, 0, -1):
            if in_core[i]:
                continue
            pa = p_loc[i]
            g = pg_b[i]
            D = ctx.badd(g, Yd[i])
            mu = ctx.bdiv(g, D)
            if mu is None:
                return None
            Yd[pa] = ctx.badd(Yd[pa], ctx.bmul(mu, Yd[i]))
            Ceff[pa] = ctx.badd(Ceff[pa], ctx.bmul(ctx.bmul(mu, mu), Ceff[i]))
            glo, ghi = pg_lo[i], pg_hi[i]
            DKlo = glo + Klo[i]
            if DKlo <= 0:
                return None
            Klo[pa] += (glo * Klo[i]) // DKlo
            Khi[pa] += _cdiv(ghi * Khi[i], ghi + Khi[i])
            mK = ctx.dhi(ghi, ghi + Klo[i])
            mh = ctx.abs_hi(mu)
            Q[pa] += ctx.r2hi(mh, mh, Q[i] + _cdiv(W[i] * W[i], DKlo))
            W[pa] += ctx.r2hi(mK, mh, W[i])
        if is_pend:
            k0, g0, glo0, _ = extra
            D = ctx.badd(g0, Yd[0])
            hr = ctx.bdiv(g0, D)
            if hr is None:
                return None
            Y[k0][k0] = ctx.badd(Y[k0][k0], ctx.bmul(hr, Yd[0]))
            yc = ctx.bmul(Ceff[0], ctx.bmul(hr, hr))
            Yp[k0][k0] = ctx.badd(Yp[k0][k0], (-yc[1], yc[0], yc[2]))
            DKlo = glo0 + Klo[0]
            if DKlo <= 0:
                return None
            hh = ctx.abs_hi(hr)
            M[k0][k0] += ctx.r2hi(hh, hh, Q[0] + _cdiv(W[0] * W[0], DKlo))
            continue
        mk, k_nodes, k_par, k_chain, p_map = extra
        Ydk = [Yd[u] for u in k_nodes]
        Cek = [Ceff[u] for u in k_nodes]
        Klok = [Klo[u] for u in k_nodes]
        Khik = [Khi[u] for u in k_nodes]
        Wk = [W[u] for u in k_nodes]
        Qk = [Q[u] for u in k_nodes]
        Cedge = [Z] * mk
        Qedge = [0] * mk
        Wab = [0] * mk
        Wba = [0] * mk
        epi = [None] * mk
        kpi = [None] * mk
        for ki in range(1, mk):
            u0 = k_nodes[ki]
            ch = k_chain[ki]
            if not ch:
                epi[ki] = (Z, pg_b[u0], Z)
                kpi[ki] = (0, 0, pg_lo[u0], pg_hi[u0], 0, 0)
                continue
            sa, y12, st, ytt = Z, pg_b[u0], Z, pg_b[u0]
            Caa = Cab = Cbb = Z
            als, bes = [], []
            for v in ch:
                gn = pg_b[v]
                Dt = ctx.badd(ctx.badd(ytt, Yd[v]), gn)
                al = ctx.bdiv(y12, Dt)
                be = ctx.bdiv(gn, Dt)
                if al is None or be is None:
                    return None
                als.append(al)
                bes.append(be)
                sty = ctx.badd(st, Yd[v])
                sa = ctx.badd(sa, ctx.bmul(al, sty))
                y12 = ctx.bmul(y12, be)
                st = ctx.bmul(be, sty)
                ytt = ctx.bmul(be, ctx.badd(ytt, Yd[v]))
                ct = ctx.badd(Cbb, Ceff[v])
                act = ctx.bmul(al, ct)
                Caa = ctx.badd(Caa, ctx.bmul(al, ctx.badd(ctx.badd(Cab, Cab), act)))
                Cab = ctx.bmul(be, ctx.badd(Cab, act))
                Cbb = ctx.bmul(ctx.bmul(be, be), ct)
            klen = len(ch)
            ph = [0] * klen
            qh = [0] * klen
            pn, qn = Z, O
            for j in range(klen - 1, -1, -1):
                pn = ctx.badd(als[j], ctx.bmul(bes[j], pn))
                qn = ctx.bmul(bes[j], qn)
                ph[j] = ctx.abs_hi(pn)
                qh[j] = ctx.abs_hi(qn)
            ksal = ksah = kstl = ksth = 0
            k12l = kttl = pg_lo[u0]
            k12h = ktth = pg_hi[u0]
            Qaa = Qab = Qbb = 0
            raa = rab = rta = rtb = 0
            for j, v in enumerate(ch):
                p_h, q_h = ph[j], qh[j]
                Qaa += ctx.r2hi(Q[v], p_h, p_h)
                Qab += ctx.r2hi(Q[v], p_h, q_h)
                Qbb += ctx.r2hi(Q[v], q_h, q_h)
                ta = rta + ctx.rhi(W[v], p_h)
                tb = rtb + ctx.rhi(W[v], q_h)
                gnl, gnh = pg_lo[v], pg_hi[v]
                DKlo = kttl + Klo[v] + gnl
                if DKlo <= 0:
                    return None
                Qaa += _cdiv(ta * ta, DKlo)
                Qab += _cdiv(ta * tb, DKlo)
                Qbb += _cdiv(tb * tb, DKlo)
                mKa = ctx.dhi(k12h, k12h + kstl + Klo[v] + gnl)
                mKb = ctx.dhi(gnh, kttl + Klo[v] + gnh)
                raa += ctx.rhi(mKa, ta)
                rab += ctx.rhi(mKa, tb)
                rta = ctx.rhi(mKb, ta)
                rtb = ctx.rhi(mKb, tb)
                ylo, yhi = kstl + Klo[v], ksth + Khi[v]
                ksal += (k12l * ylo) // (k12l + ylo + gnh)
                ksah += _cdiv(k12h * yhi, k12h + yhi + gnl)
                nk12l = (k12l * gnl) // (k12l + yhi + gnl)
                nk12h = _cdiv(k12h * gnh, k12h + ylo + gnh)
                nkstl = (gnl * ylo) // (k12h + ylo + gnl)
                nksth = _cdiv(gnh * yhi, k12l + yhi + gnh)
                nkttl = (gnl * (kttl + Klo[v])) // (kttl + Klo[v] + gnl)
                nktth = _cdiv(gnh * (ktth + Khi[v]), ktth + Khi[v] + gnh)
                k12l, k12h, kstl, ksth, kttl, ktth = nk12l, nk12h, nkstl, nksth, nkttl, nktth
            pa = k_par[ki]
            Cek[ki] = ctx.badd(Cek[ki], Caa)
            Cek[pa] = ctx.badd(Cek[pa], Cbb)
            Cedge[ki] = Cab
            Qk[ki] += Qaa
            Qk[pa] += Qbb
            Qedge[ki] = Qab
            Wk[ki] += raa
            Wk[pa] += rtb
            Wab[ki] = rab
            Wba[ki] = rta
            epi[ki] = (sa, y12, st)
            kpi[ki] = (ksal, ksah, k12l, k12h, kstl, ksth)
        Dk = [None] * mk
        mk_c = [None] * mk
        DKlo_k = [0] * mk
        mK_k = [0] * mk
        for ki in range(mk - 1, 0, -1):
            pa = k_par[ki]
            sa, y12, sb = epi[ki]
            Dk[ki] = ctx.badd(Ydk[ki], ctx.badd(sa, y12))
            mc = ctx.bdiv(y12, Dk[ki])
            if mc is None:
                return None
            mk_c[ki] = mc
            Ydk[pa] = ctx.badd(Ydk[pa], ctx.badd(sb, ctx.bmul(mc, ctx.badd(Ydk[ki], sa))))
            ksal, ksah, k12l, k12h, ksbl, ksbh = kpi[ki]
            DKlo_k[ki] = Klok[ki] + ksal + k12l
            if DKlo_k[ki] <= 0:
                return None
            mK_k[ki] = ctx.dhi(k12h, k12h + Klok[ki] + ksal)
            Klok[pa] += ksbl + (k12l * (Klok[ki] + ksal)) // DKlo_k[ki]
            Khik[pa] += ksbh + _cdiv(k12h * (Khik[ki] + ksah), k12h + Khik[ki] + ksah)
        Dk[0] = Ydk[0]
        DKlo_k[0] = Klok[0]
        if DKlo_k[0] <= 0:
            return None
        d = len(p_map)
        Hcols, Xcols, Bcols, Zcols = [], [], [], []
        for idx_p in range(d):
            pk, uk, gk = p_map[idx_p]
            rhs = [Z] * mk
            rhs[uk] = gk
            for ki in range(mk - 1, 0, -1):
                if rhs[ki] != Z:
                    rhs[k_par[ki]] = ctx.badd(rhs[k_par[ki]], ctx.bmul(mk_c[ki], rhs[ki]))
            h = [None] * mk
            h0 = ctx.bdiv(rhs[0], Dk[0])
            if h0 is None:
                return None
            h[0] = h0
            for ki in range(1, mk):
                t = ctx.bmul(mk_c[ki], h[k_par[ki]])
                if rhs[ki] != Z:
                    q0 = ctx.bdiv(rhs[ki], Dk[ki])
                    if q0 is None:
                        return None
                    t = ctx.badd(q0, t)
                h[ki] = t
            for pk2, uk2, gk2 in p_map:
                Y[pk2][pk] = ctx.bsub(Y[pk2][pk], ctx.bmul(gk2, h[uk2]))
            x = [ctx.abs_hi(z) for z in h]
            br = [ctx.rhi(Wk[ki], x[ki]) for ki in range(mk)]
            for ki in range(1, mk):
                pa = k_par[ki]
                if Wab[ki]:
                    br[ki] += ctx.rhi(Wab[ki], x[pa])
                if Wba[ki]:
                    br[pa] += ctx.rhi(Wba[ki], x[ki])
            bm = br[:]
            for ki in range(mk - 1, 0, -1):
                if bm[ki]:
                    bm[k_par[ki]] += ctx.rhi(mK_k[ki], bm[ki])
            zv = [0] * mk
            zv[0] = ctx.dhi(bm[0], DKlo_k[0])
            for ki in range(1, mk):
                zv[ki] = ctx.dhi(bm[ki], DKlo_k[ki]) + ctx.rhi(mK_k[ki], zv[k_par[ki]])
            Hcols.append(h)
            Xcols.append(x)
            Bcols.append(br)
            Zcols.append(zv)
        for i1 in range(d):
            pk1 = p_map[i1][0]
            h1, x1, b1, z1 = Hcols[i1], Xcols[i1], Bcols[i1], Zcols[i1]
            for i2 in range(i1, d):
                pk2 = p_map[i2][0]
                h2, x2, b2, z2 = Hcols[i2], Xcols[i2], Bcols[i2], Zcols[i2]
                acc = Z
                for ki in range(mk):
                    acc = ctx.badd(acc, ctx.bmul(Cek[ki], ctx.bmul(h1[ki], h2[ki])))
                for ki in range(1, mk):
                    if Cedge[ki] != Z:
                        pa = k_par[ki]
                        acc = ctx.badd(acc, ctx.bmul(Cedge[ki], ctx.badd(ctx.bmul(h1[ki], h2[pa]), ctx.bmul(h1[pa], h2[ki]))))
                jacc = (-acc[1], acc[0], acc[2])
                Yp[pk1][pk2] = ctx.badd(Yp[pk1][pk2], jacc)
                if pk1 != pk2:
                    Yp[pk2][pk1] = ctx.badd(Yp[pk2][pk1], jacc)
                qm = 0
                for ki in range(mk):
                    qm += ctx.r2hi(Qk[ki], x1[ki], x2[ki])
                for ki in range(1, mk):
                    if Qedge[ki]:
                        pa = k_par[ki]
                        qm += ctx.r2hi(Qedge[ki], x1[ki], x2[pa]) + ctx.r2hi(Qedge[ki], x1[pa], x2[ki])
                s1 = (sum(b1[ki] * z2[ki] for ki in range(mk)) + ctx.M) >> ctx.B
                s2 = (sum(b2[ki] * z1[ki] for ki in range(mk)) + ctx.M) >> ctx.B
                mv = qm + (s1 if s1 < s2 else s2)
                M[pk1][pk2] += mv
                if pk1 != pk2:
                    M[pk2][pk1] += mv
    return Y, Yp, M


def _certify(a, b, p, q, hi, tol):
    hi_f, tol_f = Fraction(hi), Fraction(tol)
    if hi_f < 0 or tol_f <= 0:
        return {"status": "INCONCLUSIVE", "upper": None, "reason": "Invalid hi or tol"}
    if len(p) != len(q):
        return {"status": "INCONCLUSIVE", "upper": None, "reason": "Port lists length mismatch"}
    if len(p) == 0:
        return {"status": "PASS", "upper": Fraction(0), "reason": "No ports"}
    pa, ea = _parse_net(a, p)
    if pa is None:
        return {"status": "INCONCLUSIVE", "upper": None, "reason": "a: " + ea}
    pb, eb = _parse_net(b, q)
    if pb is None:
        return {"status": "INCONCLUSIVE", "upper": None, "reason": "b: " + eb}
    if a==b and p==q:
        return dict(status="PASS",upper=Fraction(0),reason="identical inputs")
    gs, cs = [], []
    for _, adj, gg, cn in (pa, pb):
        for g in gg[1:]:
            if g > 0:
                gs.append(g)
        for lst in adj[1:]:
            for _, g in lst:
                if g > 0:
                    gs.append(g)
        for c in cn[1:]:
            if c > 0:
                cs.append(c)
    eW = _fexp(hi_f) if hi_f > 0 else 0
    g_exps = [_fexp(g) for g in gs]
    eG = (min(g_exps) + max(g_exps)) // 2
    W0 = Fraction(1 << eW) if eW >= 0 else Fraction(1, 1 << (-eW))
    g_sh = Fraction(1, 1 << eG) if eG >= 0 else Fraction(1 << (-eG))
    c_sh = W0 * g_sh
    hi_s = hi_f / W0
    exps = [e - eG for e in g_exps] + [_fexp(c * c_sh) for c in cs]
    mn, mx = min(exps), max(exps)
    B = max(128, 2 * max(0, -mn) + max(0, mx) + max(0, -_fexp(tol_f)) + 64)
    B = min(B, 512)
    ctx = _Ctx(B)
    ma = _build_model(pa, p, ctx, g_sh, c_sh)
    mb = _build_model(pb, q, ctx, g_sh, c_sh)
    np_ = len(p)
    Imat = [[ctx.ONE if i == j else ctx.ZERO for j in range(np_)] for i in range(np_)]
    tol_s = (tol_f.numerator << B) // tol_f.denominator
    cmin_b = mb[3]
    z_dc = None

    def eval_band(lf, rf):
        nonlocal z_dc
        l_fl = (lf.numerator << B) // lf.denominator
        r_ce = _cdiv(rf.numerator << B, rf.denominator)
        if lf == rf:
            w0 = l_fl
            h_int = 0
        else:
            if r_ce - l_fl < 2:
                return "NARROW", None, None, None
            w0 = (l_fl + r_ce) // 2
            h_int = max(w0 - l_fl, r_ce - w0)
        ra = _eval_net(ma, ctx, w0, l_fl)
        rb = _eval_net(mb, ctx, w0, l_fl)
        if ra is None or rb is None:
            return "PREC", None, None, None
        Ya, Ypa, Ma = ra
        Yb, Ypb, Mb = rb
        ci = ctx.cert_inv(Yb)
        if ci is None:
            return "PREC", None, None, None
        R, al = ci
        Zb = ctx.zb_cert(R, al)
        if w0 == 0 and z_dc is None:
            z_dc = ctx.row_hi(Zb)
        dY = ctx.mat_add(Ya, Yb, -1)
        E0 = ctx.solve_cert(R, al, dY)
        u0 = ctx.spec_upper(E0, tol_s)
        witness = ctx.fail_witness(E0, tol_f) if u0 > tol_s else None
        if witness:
            w_orig = Fraction(w0, ctx.S) * W0
            witness["omega"] = w_orig
            return "FAIL", None, None, witness
        if h_int == 0:
            return "OK", Fraction(u0, ctx.S), w0, None
        IE0 = ctx.mat_add(Imat, E0, 1)
        D1 = ctx.mat_add(Ypa, ctx.mat_mul(Ypb, IE0), -1)
        E1 = ctx.solve_cert(R, al, D1)
        Lb = ctx.solve_cert(R, al, Ypb)
        ma_r = max(sum(row) for row in Ma)
        mb_r = max(sum(row) for row in Mb)
        z = z_dc
        if l_fl > 0 and cmin_b > 0:
            lc = ctx.rlo(l_fl, cmin_b)
            if lc > 0:
                z = min(z, ctx.dhi(ctx.S, lc))
        ie0_n = ctx.spec_upper(IE0, None)
        d1_n = ctx.spec_upper(D1, None)
        rem_a = ctx.rhi(z, ctx.rhi(h_int, d1_n) + ctx.r2hi(h_int, h_int, ma_r + ctx.rhi(mb_r, ie0_n)))
        ub = u0 + rem_a
        hE1 = ctx.mat_scale(h_int, E1)
        Ep = ctx.mat_add(E0, hE1, 1)
        Em = ctx.mat_add(E0, hE1, -1)
        u1 = max(ctx.spec_upper(Ep, tol_s), ctx.spec_upper(Em, tol_s))
        v1 = max(ctx.spec_upper(ctx.mat_add(Imat, Ep, 1), None), ctx.spec_upper(ctx.mat_add(Imat, Em, 1), None))
        ypbe1_n = ctx.spec_upper(ctx.mat_mul(Ypb, E1), None)
        rem_b = ctx.rhi(z, ctx.r2hi(h_int, h_int, ma_r + ctx.rhi(mb_r, v1) + ypbe1_n))
        if u1 + rem_b < ub:
            ub = u1 + rem_b
        Zb_abs = [[ctx.abs_hi(x) for x in row] for row in Zb]
        ZbMb = ctx.rmat_mul(Zb_abs, Mb)
        zb_mb = ctx.rschur(ZbMb)
        zb_n = ctx.spec_upper(Zb, None)
        lb_n = ctx.spec_upper(Lb, None)
        rho = ctx.rhi(h_int, lb_n) + ctx.r2hi(h_int, h_int, min(ctx.rhi(zb_n, mb_r), zb_mb))
        if rho < ctx.S:
            zb_ma = ctx.rschur(ctx.rmat_mul(Zb_abs, Ma))
            abs_sum = [[ctx.abs_hi(IE0[i][j]) + ctx.abs_hi(hE1[i][j]) for j in range(np_)] for i in range(np_)]
            t_mb = min(ctx.rhi(zb_mb, v1), ctx.rschur(ctx.rmat_mul(ZbMb, abs_sum)))
            lbe1_n = ctx.spec_upper(ctx.mat_mul(Lb, E1), None)
            num_c = ctx.r2hi(h_int, h_int, zb_ma + t_mb + lbe1_n)
            rem_c = ctx.dhi(num_c, ctx.S - rho)
            if u1 + rem_c < ub:
                ub = u1 + rem_c
        return "OK", Fraction(ub, ctx.S), w0, None

    st0, ub0, _, msg0 = eval_band(Fraction(0), Fraction(0))
    if st0 == "FAIL":
        return dict(status="FAIL",upper=None,witness=msg0,reason="Verified violation at w="+str(msg0["omega"]))
    if st0 != "OK":
        return {"status": "INCONCLUSIVE", "upper": None, "reason": "DC evaluation failed (" + st0 + ")"}
    if hi_f == 0:
        if ub0 <= tol_f:
            return {"status": "PASS", "upper": ub0, "reason": "Certified at DC"}
        return {"status": "INCONCLUSIVE", "upper": ub0, "reason": "DC upper bound exceeds tol without FAIL witness"}
    sth, ubh, _, msgh = eval_band(hi_s, hi_s)
    if sth == "FAIL":
        return dict(status="FAIL",upper=None,witness=msgh,reason="Verified violation at w="+str(msgh["omega"]))
    st, ub, w0, msg = eval_band(Fraction(0), hi_s)
    if st == "FAIL":
        return dict(status="FAIL",upper=None,witness=msg,reason="Verified violation at w="+str(msg["omega"]))
    if st != "OK":
        return {"status": "INCONCLUSIVE", "upper": None, "reason": "Initial band failed (" + st + ")"}
    if ub <= tol_f:
        return {"status": "PASS", "upper": ub, "reason": "Certified in 1 band"}
    heap = [(-ub, Fraction(0), hi_s, w0)]
    max_pass = Fraction(0)
    evals = 3
    max_evals = 256
    while heap:
        neg_u, lf, rf, mid_i = heapq.heappop(heap)
        par_u = -neg_u
        if evals + 2 > max_evals:
            rem_max = max([max_pass, par_u] + [-x[0] for x in heap])
            return {"status": "INCONCLUSIVE", "upper": rem_max, "reason": f"Work cap ({max_evals} evals) reached"}
        mid_f = Fraction(mid_i, ctx.S)
        for cl, cr in ((lf, mid_f), (mid_f, rf)):
            evals += 1
            st, cub, cw0, cmsg = eval_band(cl, cr)
            if st == "FAIL":
                return dict(status="FAIL",upper=None,witness=cmsg,reason="Verified violation at w="+str(cmsg["omega"]))
            if st != "OK":
                rem_max = max([max_pass, par_u] + [-x[0] for x in heap])
                return {"status": "INCONCLUSIVE", "upper": rem_max, "reason": f"Band certification stopped ({st})"}
            if cub <= tol_f:
                if cub > max_pass:
                    max_pass = cub
            else:
                heapq.heappush(heap, (-cub, cl, cr, cw0))
    return {"status": "PASS", "upper": max_pass, "reason": f"All bands certified in {evals} evals"}

def certify(a,b,p,q,hi,tol):
    """Uniform relative port error for two RC forests. Ground is 0.
    Inputs: (node count, resistor triples, grounded capacitor triples).
    Numeric parameters must be int, Fraction or exact decimal/rational strings.
    A FAIL vector is in original port voltage coordinates, up to scale.
    """
    def exact(x):
        if type(x) not in (int, Fraction, str):
            raise ValueError("use integer, Fraction or exact string")
        return Fraction(x)
    def net(x):
        n,rs,cs=x
        if type(n)!=int or n<1: raise ValueError("node count")
        def edges(es):
            z=[]
            for i,j,v in es:
                if type(i)!=int or type(j)!=int or i==j:
                    raise ValueError("node index")
                z.append((i,j,exact(v)))
            return z
        return n,edges(rs),edges(cs)
    try:
        p,q=list(p),list(q)
        if not p or any(type(i)!=int for i in p+q):
            raise ValueError("port index")
        return _certify(net(a),net(b),p,q,exact(hi),exact(tol))
    except (ArithmeticError,ValueError,TypeError) as e:
        return dict(status="INCONCLUSIVE",upper=None,reason=str(e))
