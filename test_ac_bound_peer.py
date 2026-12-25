import random, unittest
from fractions import Fraction as F
from math import prod
from rc_port_audit import ac_bound as ab

def z(net, w):  # dense exact real/imag nodal solve; independent of moments
    n, res, caps = net; N = 2 * n
    M = [[F(0)] * (N + 1) for _ in range(N)]
    for u, v, r in res:
        for o in (0, n):
            for p, q in ((u, v), (v, u)):
                if p:
                    M[o+p-1][o+p-1] += 1 / F(r)
                    if q: M[o+p-1][o+q-1] -= 1 / F(r)
    for u, c in caps:
        M[u-1][n+u-1] -= w * F(c); M[n+u-1][u-1] += w * F(c)
    M[0][N] = F(1)
    for i in range(N):
        pv = M[i][i]; M[i] = [x / pv for x in M[i]]
        for j in range(N):
            f = M[j][i]
            if j != i and f: M[j] = [x - f * y for x, y in zip(M[j], M[i])]
    return M[0][N], M[n][N]

class Audit(unittest.TestCase):
    def test_random_against_dense(self):
        g, seen = random.Random(7), set()
        for _ in range(25):
            n = g.randint(1, 4); p = lambda x: x * F(100 + g.randint(-3, 3), 100)
            res = [(i, g.randint(1, i-1), g.randint(1, 9)) for i in range(2, n+1)]
            res.append((g.randint(1, n), 0, g.randint(1, 9)))
            a = (n, res, [(i, g.randint(1, 9)) for i in range(1, n+1)])
            b = (n, [(u, v, p(r)) for u, v, r in res], [(u, p(c)) for u, c in a[2]])
            for hi in (F(1, 1000), F(1, 50), F(2)):
                s = [(z(a, hi*k/4), z(b, hi*k/4)) for k in range(5)]
                mag = [x[0]**2 + x[1]**2 for x, _ in s]
                err = [(y[0]-x[0])**2 + (y[1]-x[1])**2 for x, y in s]
                self.assertEqual(mag, sorted(mag, reverse=True))
                for tol in (F(1, 1000), F(1, 10)):
                    r = ab.certify_large(a, b, hi, tol); seen.add(r["status"])
                    for e, m in zip(err, mag): self.assertLessEqual(e, r["upper"]**2 * m)
                    if r["status"] == "PASS": self.assertLessEqual(r["upper"], tol)
                    if r["status"] == "FAIL":
                        self.assertTrue(any(err[k] > tol**2 * mag[k] for k in (0, 4)))
        self.assertLessEqual({"PASS", "FAIL"}, seen)
    def test_identical(self):
        r = ab.certify_large((1, [(1,0,1)], [(1,1)]), (1, [(0,1,2), (1,0,2)], [(1,1)]), 100, 0)
        self.assertEqual((r["status"], r["upper"]), ("PASS", 0))
    def test_bit_growth(self):  # documents issue 1; revise after the fix
        P = [q for q in range(1009, 2000) if all(q % d for d in range(2, 45))][:60]
        res = [(i+1, (i+2) % 61, F(1, q)) for i, q in enumerate(P)]
        self.assertEqual(ab._moments(ab._parse_tree((60, res, [])))[0].denominator, prod(P))
if __name__ == "__main__": unittest.main()
