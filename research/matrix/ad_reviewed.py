from fractions import Fraction
import math

C0, C1 = (Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))

def to_frac(x):
    if isinstance(x, bool): raise ValueError("bool")
    if isinstance(x, (int, Fraction)): return Fraction(x)
    if isinstance(x, float) and math.isfinite(x): return Fraction(x)
    raise ValueError("bad scalar")

def cfromf(z):
    if not (math.isfinite(z.real) and math.isfinite(z.imag)): raise ValueError("non-finite")
    return (Fraction(z.real), Fraction(z.imag))

def sqrt_up(x, bits=53):
    x = Fraction(x)
    if x < 0: raise ValueError("neg sqrt")
    if x == 0: return Fraction(0)
    p, q = x.numerator, x.denominator
    k = max(bits, (q.bit_length() - p.bit_length() + 1) // 2 + bits)
    m = ((p << (2 * k)) + q - 1) // q
    return Fraction(math.isqrt(m - 1) + 1, 1 << k)

def sqrt_dn(x, bits=53):
    x = Fraction(x)
    if x < 0: raise ValueError("neg sqrt")
    if x == 0: return Fraction(0)
    p, q = x.numerator, x.denominator
    k = max(bits, (q.bit_length() - p.bit_length() + 1) // 2 + bits)
    return Fraction(math.isqrt((p << (2 * k)) // q), 1 << k)

def cabs2(a): return a[0]*a[0] + a[1]*a[1]
def rm_t(A): return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]
def cm_t(A): return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]
def cm_h(A): return [[(A[i][j][0], -A[i][j][1]) for i in range(len(A))] for j in range(len(A[0]))]
def rmm(A, B):
    q = len(B[0])
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(q)] for i in range(len(A))]
def rc_mm(R, C):
    q = len(C[0])
    return [[(sum(R[i][k]*C[k][j][0] for k in range(len(C))),
              sum(R[i][k]*C[k][j][1] for k in range(len(C)))) for j in range(q)] for i in range(len(R))]
def cmm(A, B):
    klen, q = len(B), len(B[0])
    return [[(sum(A[i][k][0]*B[k][j][0] - A[i][k][1]*B[k][j][1] for k in range(klen)),
              sum(A[i][k][0]*B[k][j][1] + A[i][k][1]*B[k][j][0] for k in range(klen)))
             for j in range(q)] for i in range(len(A))]
def ccomb(A, s, B):
    return [[(A[i][j][0] + s*B[i][j][0], A[i][j][1] + s*B[i][j][1])
             for j in range(len(A[0]))] for i in range(len(A))]
def cfrob_up(A): return sqrt_up(sum(cabs2(z) for r in A for z in r))
def rfrob_up(A): return sqrt_up(sum(x*x for r in A for x in r))

def to_mat(M):
    if not M or not M[0]: raise ValueError("empty")
    w = len(M[0])
    if any(len(r) != w for r in M): raise ValueError("ragged")
    return [[to_frac(x) for x in r] for r in M]

def is_sym(M):
    n = len(M)
    return len(M[0]) == n and all(M[i][j] == M[j][i] for i in range(n) for j in range(i + 1, n))

def full_col_rank(B):
    n, p = len(B), len(B[0])
    M, r = [row[:] for row in B], 0
    for c in range(p):
        piv = next((i for i in range(r, n) if M[i][c] != 0), -1)
        if piv < 0: return False
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        for i in range(r + 1, n):
            if M[i][c] != 0:
                f = M[i][c] / pv
                for j in range(c + 1, p): M[i][j] -= f * M[r][j]
        r += 1
    return True

def is_exact_psd(C):
    n = len(C)
    if all(C[i][i] >= sum(abs(C[i][j]) for j in range(n) if j != i) for i in range(n)):
        return True
    S = [row[:] for row in C]
    for k in range(n):
        if any(S[i][i] < 0 for i in range(k, n)): return False
        m = max(range(k, n), key=lambda i: S[i][i])
        if S[m][m] == 0:
            return all(S[i][j] == 0 for i in range(k, n) for j in range(i + 1, n))
        if m != k:
            S[k], S[m] = S[m], S[k]
            for r in S: r[k], r[m] = r[m], r[k]
        d = S[k][k]
        for i in range(k + 1, n):
            lik = S[i][k]
            if lik != 0:
                for j in range(i, n):
                    S[i][j] -= lik * S[j][k] / d
                    S[j][i] = S[i][j]
    return True

def factor_spd_cert(G):
    n = len(G)
    Gf = [[float(x) for x in r] for r in G]
    L = [[0.0]*n for _ in range(n)]
    for i in range(n):
        s = Gf[i][i] - sum(L[i][k]*L[i][k] for k in range(i))
        if not math.isfinite(s) or s <= 0.0: return None
        L[i][i] = math.sqrt(s)
        for j in range(i + 1, n):
            L[j][i] = (Gf[j][i] - sum(L[j][k]*L[i][k] for k in range(i))) / L[i][i]
    Ff = [[0.0]*n for _ in range(n)]
    for i in range(n):
        Ff[i][i] = 1.0 / L[i][i]
        for j in range(i): Ff[i][j] = -sum(L[i][k]*Ff[k][j] for k in range(j, i)) / L[i][i]
    F = [[to_frac(x) for x in r] for r in Ff]
    FG = rmm(F, G)
    e2 = Fraction(0)
    for i in range(n):
        for j in range(n):
            s = sum(FG[i][k]*F[j][k] for k in range(n)) - (1 if i == j else 0)
            e2 += s*s
    if e2 >= 1: return None
    eps = sqrt_up(e2)
    if eps >= 1: return None
    return F, eps, Fraction(1) / sqrt_dn(Fraction(1) - eps)

def cert_hpd(K):
    p = len(K)
    Kf = [[complex(float(z[0]), float(z[1])) for z in r] for r in K]
    L = [[0j]*p for _ in range(p)]
    for i in range(p):
        s = Kf[i][i].real - sum(abs(L[i][k])**2 for k in range(i))
        if not math.isfinite(s) or s <= 0.0: return False
        L[i][i] = math.sqrt(s)
        for j in range(i + 1, p):
            L[j][i] = (Kf[j][i] - sum(L[j][k]*L[i][k].conjugate() for k in range(i))) / L[i][i]
    Ff = [[0j]*p for _ in range(p)]
    for i in range(p):
        Ff[i][i] = 1.0 / L[i][i]
        for j in range(i): Ff[i][j] = -sum(L[i][k]*Ff[k][j] for k in range(j, i)) / L[i][i]
    F = [[cfromf(z) for z in r] for r in Ff]
    S = cmm(cmm(F, K), cm_h(F))
    e2 = sum(cabs2((S[i][j][0] - (1 if i == j else 0), S[i][j][1])) for i in range(p) for j in range(p))
    return e2 < 1

def spec_upper(M):
    p = len(M)
    if p == 1: return sqrt_up(cabs2(M[0][0]))
    H = cmm(cm_h(M), M)
    tr = sum(H[i][i][0] for i in range(p))
    if tr == 0: return Fraction(0)
    Hf = [[complex(float(z[0]), float(z[1])) for z in r] for r in H]
    best = 0.0
    for sd in range(p):
        v = [1.0+0j if i == sd else 0j for i in range(p)]
        for _ in range(25):
            w = [sum(Hf[i][j]*v[j] for j in range(p)) for i in range(p)]
            nrm = math.sqrt(sum(abs(x)**2 for x in w))
            if nrm == 0.0: break
            v, best = [x / nrm for x in w], max(best, nrm)
    s = to_frac(best * (1.0 + 1e-6)) if math.isfinite(best) and best > 0 else tr
    for mul in (Fraction(1), Fraction(101, 100), Fraction(11, 10)):
        cand = min(tr, s*mul + tr*Fraction(1, 10**12))
        if cand >= tr: break
        K = [[(cand - H[i][j][0], -H[i][j][1]) if i == j else (-H[i][j][0], -H[i][j][1])
              for j in range(p)] for i in range(p)]
        if cert_hpd(K): return sqrt_up(cand)
    return sqrt_up(tr)

def spec_lower_witness(M):
    p = len(M)
    if p == 1: return sqrt_dn(cabs2(M[0][0])), [C1]
    H = cmm(cm_h(M), M)
    Hf = [[complex(float(z[0]), float(z[1])) for z in r] for r in H]
    bv, bn = [C1 if i == 0 else C0 for i in range(p)], Fraction(0)
    for sd in range(p):
        v = [1.0+0j if i == sd else 0j for i in range(p)]
        for _ in range(25):
            w = [sum(Hf[i][j]*v[j] for j in range(p)) for i in range(p)]
            nrm = math.sqrt(sum(abs(x)**2 for x in w))
            if nrm == 0.0: break
            v = [x / nrm for x in w]
        vq = [cfromf(x) for x in v]
        vn2 = sum(cabs2(x) for x in vq)
        if vn2 == 0: continue
        mv = [(sum(M[i][j][0]*vq[j][0] - M[i][j][1]*vq[j][1] for j in range(p)),
               sum(M[i][j][0]*vq[j][1] + M[i][j][1]*vq[j][0] for j in range(p))) for i in range(p)]
        lb = sqrt_dn(sum(cabs2(x) for x in mv) / vn2)
        if lb > bn: bn, bv = lb, vq
    return bn, bv

def csolve_f(A, B):
    n, p = len(A), len(B[0])
    M = [A[i][:] + B[i][:] for i in range(n)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(M[i][k]))
        if abs(M[piv][k]) == 0.0: return None
        M[k], M[piv] = M[piv], M[k]
        pv = M[k][k]
        for i in range(k + 1, n):
            f = M[i][k] / pv
            if f != 0j:
                for j in range(k + 1, n + p): M[i][j] -= f * M[k][j]
    X = [[0j]*p for _ in range(n)]
    for i in range(n - 1, -1, -1):
        pv = M[i][i]
        for c in range(p):
            X[i][c] = (M[i][n + c] - sum(M[i][j]*X[j][c] for j in range(i + 1, n))) / pv
    return X

def prep_model(triple):
    G, C, B = (to_mat(x) for x in triple)
    n, p = len(G), len(B[0])
    if len(C) != n or len(B) != n or not (1 <= p <= n): return None, "bad_dims"
    if not (is_sym(G) and is_sym(C)): return None, "not_symmetric"
    if not full_col_rank(B): return None, "B_rank_deficient"
    if not is_exact_psd(C): return None, "C_not_PSD"
    fac = factor_spd_cert(G)
    if fac is None: return None, "G_not_cert_SPD"
    F, eps, alpha = fac
    mu = rfrob_up(rmm(rmm(F, C), rm_t(F))) / (Fraction(1) - eps)
    return (G, C, B, rm_t(B), F, alpha, mu), None

def eval_at(mod, w0, need_V):
    G, C, B, Bt, F, alpha, mu = mod
    n, p, wf = len(G), len(B[0]), float(w0)
    Af = [[complex(float(G[i][j]), wf*float(C[i][j])) for j in range(n)] for i in range(n)]
    Xf = csolve_f(Af, [[complex(float(x), 0.0) for x in r] for r in B])
    if Xf is None: return None
    X0 = [[cfromf(z) for z in r] for r in Xf]
    GX, CX = rc_mm(G, X0), rc_mm(C, X0)
    RX = [[(B[i][j] - GX[i][j][0] + w0*CX[i][j][1], -GX[i][j][1] - w0*CX[i][j][0])
           for j in range(p)] for i in range(n)]
    rhoX = alpha * cfrob_up(rc_mm(F, RX))
    Z0 = ccomb(rc_mm(Bt, X0), Fraction(1), cmm(cm_t(X0), RX))
    rZ0 = rhoX * rhoX
    T1 = cmm(cm_t(X0), CX)  # unconjugated transpose
    Z1 = [[(T1[i][j][1], -T1[i][j][0]) for j in range(p)] for i in range(p)]  # -j * T1
    Uhat = rc_mm(F, CX)
    uhat = alpha * cfrob_up(Uhat)
    rZ1 = 2*rhoX*uhat + mu*rhoX*rhoX
    mu0 = mu if w0 == 0 else min(mu, Fraction(1)/w0)
    u0 = uhat + mu0*rhoX
    v0 = rhoV = PY = None
    if need_V:
        Yf = csolve_f(Af, [[complex(float(z[0]), float(z[1])) for z in r] for r in CX])
        if Yf is None: return None
        Y0 = [[cfromf(z) for z in r] for r in Yf]
        GY, CY = rc_mm(G, Y0), rc_mm(C, Y0)
        RY = [[(CX[i][j][0] - GY[i][j][0] + w0*CY[i][j][1],
                CX[i][j][1] - GY[i][j][1] - w0*CY[i][j][0]) for j in range(p)] for i in range(n)]
        rhoV = mu0*rhoX + alpha*cfrob_up(rc_mm(F, RY))
        PY = cmm(cm_h(Y0), GY)  # Y0^H G Y0
        v0 = sqrt_up(sum(PY[i][i][0] for i in range(p))) + rhoV
    return (Z0, rZ0, Z1, rZ1, Uhat, u0, mu0, rhoX, v0, rhoV, PY)

def _certify(a, b, hi, tol, max_evals=400):
    try:
        hi, tol = to_frac(hi), to_frac(tol)
    except Exception as e:
        return {"status": "INCONCLUSIVE", "reason": f"bad_arg:{e}"}
    if hi < 0 or tol < 0: return {"status": "INCONCLUSIVE", "reason": "neg_hi_or_tol"}
    try:
        ma, ea = prep_model(a)
        mb, eb = prep_model(b)
    except Exception as e:
        return {"status": "INCONCLUSIVE", "reason": f"bad_matrix:{e}"}
    if ea or eb: return {"status": "INCONCLUSIVE", "reason": ea or eb}
    p = len(ma[2][0])
    if p != len(mb[2][0]): return {"status": "INCONCLUSIVE", "reason": "port_mismatch"}
    min_w = max(Fraction(1, 10**18), hi * Fraction(1, 10**15))
    q, evals, worst = [(Fraction(0), hi)], 0, Fraction(0)
    Ip_f = [[1.0+0j if i == j else 0j for j in range(p)] for i in range(p)]
    while q:
        lo, ri = q.pop(0)
        evals += 1
        w0, h, need_V = (lo + ri)/2, (ri - lo)/2, lo > 0
        ea_m, eb_m = eval_at(ma, w0, need_V), eval_at(mb, w0, need_V)
        if ea_m is None or eb_m is None:
            return {"status": "INCONCLUSIVE", "reason": "solve_failed", "interval": (lo, ri)}
        Za0, rZa0, Za1, rZa1, UaH, ua0, mua0, rXa, va0, rVa, PYa = ea_m
        Zb0, rZb0, Zb1, rZb1, UbH, ub0, mub0, rXb, vb0, rVb, PYb = eb_m
        Waf = csolve_f([[complex(float(z[0]), float(z[1])) for z in r] for r in Za0], Ip_f)
        if Waf is None:
            return {"status": "INCONCLUSIVE", "reason": "Za_inv_failed", "interval": (lo, ri)}
        Wa = [[cfromf(z) for z in r] for r in Waf]
        ZaWa = cmm(Za0, Wa)
        RW = [[((1 if i == j else 0) - ZaWa[i][j][0], -ZaWa[i][j][1]) for j in range(p)] for i in range(p)]
        wF = cfrob_up(Wa)
        epsW = cfrob_up(RW) + rZa0*wF
        if epsW >= 1:
            return {"status": "INCONCLUSIVE", "reason": "ill_cond_Za", "interval": (lo, ri)}
        inv1 = Fraction(1) / (Fraction(1) - epsW)
        D0 = ccomb(Zb0, Fraction(-1), Za0)
        E0 = cmm(D0, Wa)
        e0F = cfrob_up(E0)
        rE0 = ((rZa0 + rZb0)*wF + e0F*epsW) * inv1
        lb0, vwit = spec_lower_witness(E0)
        if lb0 - rE0 > tol:
            return {"status": "FAIL", "witness": {"w": w0, "v": vwit, "lb": lb0 - rE0}, "evals": evals}
        D1 = ccomb(Zb1, Fraction(-1), Za1)
        N1 = ccomb(D1, Fraction(-1), cmm(E0, Za1))
        E1 = cmm(N1, Wa)
        e1F = cfrob_up(E1)
        rN1 = (rZa1 + rZb1) + rE0*cfrob_up(Za1) + (e0F + rE0)*rZa1
        rE1 = (rN1*wF + e1F*epsW) * inv1
        ka = (cfrob_up(cmm(Za1, Wa)) + rZa1*wF) * inv1
        uWa = ma[5]*cfrob_up(cmm(UaH, Wa)) + mua0*rXa*wF
        uWb = mb[5]*cfrob_up(cmm(UbH, Wa)) + mub0*rXb*wF
        da2, db2 = ua0*uWa*inv1, ub0*uWb*inv1
        if need_V:
            sc = w0 / lo
            WaH = cm_h(Wa)
            vWa = sqrt_up(sum(cmm(WaH, cmm(PYa, Wa))[i][i][0] for i in range(p))) + rVa*wF
            vWb = sqrt_up(sum(cmm(WaH, cmm(PYb, Wa))[i][i][0] for i in range(p))) + rVb*wF
            da2 = min(da2, sc*min(ua0*vWa, va0*uWa)*inv1)
            db2 = min(db2, sc*min(ub0*vWb, vb0*uWb)*inv1)
        eta = h*ka + h*h*da2
        if eta < 1:
            Mlin = max(spec_upper(ccomb(E0, -h, E1)), spec_upper(ccomb(E0, h, E1))) + rE0 + h*rE1
            Mrem = (h*h / (Fraction(1) - eta)) * (db2 + (1 + Mlin)*da2 + (e1F + rE1)*ka)
            ub = Mlin + Mrem
            if ub <= tol:
                worst = max(worst, ub)
                continue
        if ri == lo or (ri - lo) <= min_w or evals >= max_evals:
            return {"status": "INCONCLUSIVE", "reason": "budget_or_width", "interval": (lo, ri), "evals": evals}
        q.append((lo, w0)); q.append((w0, ri))
    return {"status": "PASS", "upper_bound": worst, "evals": evals}

def certify(*args, **kw):
    try: return _certify(*args, **kw)
    except (ArithmeticError, ValueError, TypeError) as e:
        return {"status": "INCONCLUSIVE", "reason": f"numeric:{e}"}

def csolve_q(A, B):
    n = len(A)
    M = [A[i][:] + B[i][:] for i in range(n)]
    for k in range(n):
        piv = next(i for i in range(k, n) if M[i][k] != C0)
        M[k], M[piv] = M[piv], M[k]
        d, d2 = M[k][k], cabs2(M[k][k])
        M[k] = [((x[0]*d[0] + x[1]*d[1])/d2, (x[1]*d[0] - x[0]*d[1])/d2) for x in M[k]]
        for i in range(n):
            if i != k:
                f = M[i][k]
                M[i] = [(x[0] - f[0]*y[0] + f[1]*y[1], x[1] - f[0]*y[1] - f[1]*y[0])
                        for x, y in zip(M[i], M[k])]
    return [r[n:] for r in M]

def exact_Z(m, w):
    G, C, B = (to_mat(x) for x in m)
    n = len(G)
    A = [[(G[i][j], w*C[i][j]) for j in range(n)] for i in range(n)]
    return rc_mm(rm_t(B), csolve_q(A, [[(x, Fraction(0)) for x in r] for r in B]))

def exact_err2(a, b, w, v):
    vc = [[z] for z in v]
    u = csolve_q(exact_Z(a, w), vc)
    e = ccomb(cmm(exact_Z(b, w), u), Fraction(-1), vc)
    return sum(cabs2(r[0]) for r in e) / sum(cabs2(z) for z in v)

def run_tests():
    g, c = Fraction(1, 100), Fraction(1, 10**11)
    Ga = [[2*g,-g,0,0], [-g,3*g,-g,0], [0,-g,3*g,-g], [0,0,-g,5*g]]
    Ca = [[11*c/5,-c/5,0,0], [-c/5,6*c/5,0,0], [0,0,c,0], [0,0,0,2*c]]
    Ba = [[1,0], [0,1], [0,0], [0,0]]
    T = [[1,1,0], [0,1,1], [1,0,2]]
    proj = lambda M: rmm(rm_t(T), rmm(M, T))
    Gb0 = [[2*g,-g,0], [-g,3*g,-g], [0,-g,3*g]]
    Cb0 = [[11*c/5,-c/5,0], [-c/5,6*c/5,0], [0,0,c]]
    Bb0 = [[1,0], [0,1], [0,0]]
    Gb, Cb, Bb = proj(Gb0), proj(Cb0), rmm(rm_t(T), Bb0)
    assert all(isinstance(x, (int, Fraction)) for M in (Ga, Ca, Gb, Cb, Bb) for r in M for x in r)
    assert is_sym(Gb) and is_sym(Cb)
    hi, tol = 6300000000, Fraction(1, 10)
    # 1) 2-port dense non-M-matrix projected PASS
    r1 = certify((Ga, Ca, Ba), (Gb, Cb, Bb), hi, tol)
    assert r1["status"] == "PASS" and r1["upper_bound"] <= tol
    # 2) 2-port projected FAIL (DC matches ~1%, fails at high frequency)
    Cb_bad = proj([[11*c/5,-c/5,0], [-c/5,17*c/10,0], [0,0,c]])
    r2 = certify((Ga, Ca, Ba), (Gb, Cb_bad, Bb), hi, tol)
    assert r2["status"] == "FAIL" and r2["witness"]["lb"] > tol
    # Self-audit witness independently at w*
    wit = r2["witness"]
    assert 0 <= wit["w"] <= hi
    assert exact_err2((Ga, Ca, Ba), (Gb, Cb_bad, Bb), wit["w"], wit["v"]) >= wit["lb"]**2 > tol**2
    # 3) 2-port singular PSD C (rank 2; Cb dense & non-diagonally-dominant) PASS
    Ca_s = [[2*c,0,0,0], [0,0,0,0], [0,0,c,0], [0,0,0,0]]
    Cb_s = proj([[2*c,0,0], [0,0,0], [0,0,c]])
    r3 = certify((Ga, Ca_s, Ba), (Gb, Cb_s, Bb), hi, tol)
    assert r3["status"] == "PASS" and r3["upper_bound"] <= tol
    # 4) Self-audit negative structural checks
    assert certify((Ga, Ca, Ba), (Gb, [[-1,0,0],[0,1,0],[0,0,1]], Bb), hi, tol)["reason"] == "C_not_PSD"
    assert certify((Ga, Ca, [[1,2],[0,0],[0,0],[0,0]]), (Gb, Cb, Bb), hi, tol)["reason"] == "B_rank_deficient"
    assert certify(([[2,-1,0,0],[0,3,-1,0],[0,-1,3,-1],[0,0,-1,5]], Ca, Ba), (Gb, Cb, Bb), hi, tol)["reason"] == "not_symmetric"
    return r1, r2, r3
