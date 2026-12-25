from decimal import Decimal
from fractions import Fraction
import unittest
from rc_port_audit.oracle import audit, exact_ports
from rc_port_audit.reducer import reduce_dc

class AdversarialExactBoundaryTests(unittest.TestCase):
    EPS = Fraction(1, 10**18)
    def _check(self, n, R, C, P, budget):
        out = reduce_dc(n, R, C, P, budget)
        rep = audit(n, R, C, P, budget, out)
        self.assertTrue(rep["ok"], rep["errors"])
        self.assertEqual(rep["before"], exact_ports(n, R, P))
        return out, rep

    def test_mixed_types_unsorted_ports_and_zero_tol_audit(self):
        R = [(0, 3, "1/3"), (1, 3, Decimal("3")), (2, 3, 3)]
        C = [(0, 3, "1/4"), (1, 3, Decimal("0.25")), (2, 3, 0.5)]
        P = [2, 0, 1]
        out, rep = self._check(4, R, C, P, Decimal("0.1"))
        self.assertEqual((out["history"], rep["max_rel_error"]), ([(0, 3)], Fraction(1, 10)))
        out2, rep2 = self._check(4, R, C, P, Fraction(1, 10) - self.EPS)
        self.assertEqual((out2["history"], rep2["max_rel_error"]), ([], 0))
        bad_a = {**out, "after": {**out["after"], (0, 1): Fraction(3) + self.EPS}}
        bad_c = {**out, "capacitors": [(u, v, Fraction(str(w)) + self.EPS) for u, v, w in out["capacitors"]]}
        self.assertFalse(audit(4, R, C, P, "1/10", bad_a)["ok"])
        self.assertFalse(audit(4, R, C, P, "1/10", bad_c)["ok"])

    def test_wheatstone_zero_and_asymmetric_exact_boundary(self):
        Rb = [(0, 1, 1), (0, 2, 1), (1, 3, 1), (2, 3, 1), (1, 2, 10)]
        Cb = [(1, 2, 0.1), (0, 1, 0.2), (0, 2, 0.3)]
        out0, rep0 = self._check(4, Rb, Cb, [3, 0], 0)
        self.assertEqual((out0["history"], rep0["max_rel_error"]), ([(1, 2)], 0))
        Ra = [(0, 1, 1), (0, 2, 1), (1, 3, 1), (2, 3, 2), (1, 2, 10)]
        b = Fraction(5, 201)
        out1, rep1 = self._check(4, Ra, Cb, [3, 0], b)
        self.assertEqual((out1["history"], rep1["max_rel_error"]), ([(1, 2)], b))
        self.assertEqual(self._check(4, Ra, Cb, [3, 0], b - self.EPS)[0]["history"], [])

    def test_cumulative_and_parallel_bundle_boundaries(self):
        Rc = [(0, 1, 1), (1, 2, 1), (2, 3, 8)]
        out1, rep1 = self._check(4, Rc, [], [0, 3], Fraction(1, 5))
        self.assertEqual((out1["history"], rep1["max_rel_error"]), ([(0, 1), (1, 2)], Fraction(1, 5)))
        self.assertEqual(self._check(4, Rc, [], [0, 3], Fraction(1, 5) - self.EPS)[0]["history"], [(0, 1)])
        Rp = [(0, 1, 10), (1, 0, 10), (1, 2, 8)]
        self.assertEqual(self._check(3, Rp, [], [0, 2], Fraction(5, 13))[0]["history"], [(0, 1)])
        self.assertEqual(self._check(3, Rp, [], [0, 2], Fraction(5, 13) - self.EPS)[0]["history"], [])
        self.assertEqual(self._check(3, Rp, [], [0, 2], Fraction(8, 13))[0]["history"], [(1, 2)])
