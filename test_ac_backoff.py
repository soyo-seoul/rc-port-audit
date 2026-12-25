import unittest
from fractions import Fraction
from rc_port_audit import ac_reduce
from rc_port_audit.ac import reduce_ac

def z_chain(net, w):
    n, res, caps = net
    re = {(min(u, v), max(u, v)): float(r) for u, v, r in res}
    cm = {v: float(c) for v, _, c in caps}
    y = 1.0 / re[(0, n)] + 1j * w * cm.get(n, 0.0)
    for k in range(n - 1, 0, -1):
        y = 1.0 / (re[(k, k + 1)] + 1.0 / y) + 1j * w * cm.get(k, 0.0)
    return 1.0 / y

class AuditAcReduceTests(unittest.TestCase):
    def test_false_pass_large_ac_error(self):
        a = (4, [(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 0, 1)], [(i, 0, 1) for i in range(1, 5)])
        out = reduce_ac(a, [1, 4], 1, "0.05")
        za, zb = z_chain(a, 1.0), z_chain(out["net"], 1.0)
        self.assertLessEqual(abs(zb - za), 0.05 * abs(za))

    def test_validation_edges(self):
        with self.assertRaises((TypeError, ValueError)):
            ac_reduce.reduce_ticer((1, [(1, 0, "1e10000000")], []), [1], lambda x, y: {"status": "PASS"})
        with self.assertRaises(TypeError):
            ac_reduce.reduce_ticer((1, [(1, 0, 1)], []), [1], None)

    def test_tau_underflow_zero_cap_order(self):
        a = (4, [(1, 2, Fraction(1, 10**325)), (2, 3, 1), (3, 4, 1), (4, 0, 10)], [(3, 0, 1)])
        ans = iter(["FAIL", "PASS"])
        out = ac_reduce.reduce_ticer(a, [1, 4], lambda x, y: {"status": next(ans)})
        self.assertEqual(out["net"][2], ((2, 0, Fraction(1)),))

    def test_grid_collapse_and_backoff_gap(self):
        a = (3, [(1, 2, 1), (2, 3, 1), (3, 0, 10)], [(1, 0, 10**20), (2, 0, Fraction(1, 10))])
        out = ac_reduce.reduce_ticer(a, [1, 3], lambda x, y: {"status": "PASS"})
        self.assertAlmostEqual(float({u:c for u,_,c in out["net"][2]}[2]), 0.05, places=6)
        b = (5, [(i, i + 1, 1) for i in range(1, 5)] + [(5, 0, 10)], [(i, 0, 1) for i in range(1, 6)])
        out2 = ac_reduce.reduce_ticer(b, [1, 5], lambda x, y: {"status": "FAIL"}, max_attempts=2)
        self.assertEqual(len(out2["attempts"]), 2)
