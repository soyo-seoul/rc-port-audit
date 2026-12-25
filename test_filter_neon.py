from fractions import Fraction
import unittest
from rc_port_audit.filter_opus import reduce_certified
from rc_port_audit.reducer import reduce_dc


class AuditTests(unittest.TestCase):
    def check(self, n, res, cap, ports, budget):
        stats = {}
        got = reduce_certified(n, res, cap, ports, budget, stats=stats)
        self.assertEqual(repr(got), repr(reduce_dc(n, res, cap, ports, budget)))
        return stats

    def test_budget_plus_minus_tiny(self):
        res, exact = [(0, 1, 1), (1, 2, 3)], Fraction(1, 4)
        for delta in (-Fraction(1, 10**40), -Fraction(1, 2**55), 0,
                      Fraction(1, 2**55), Fraction(1, 10**40)):
            with self.subTest(delta=delta):
                self.assertEqual(self.check(3, res, [], [0, 2], exact + delta)["fallback"], 1)

    def test_extreme_budgets_and_scales(self):
        for res in ([(0, 1, "1e-3000"), (1, 2, "2e-3000")],
                    [(0, 1, "1e3000"), (1, 2, "3e3000")],
                    [(0, 1, 1), (1, 2, 2**200)],
                    [(0, 1, 1), (1, 2, 2**201)],
                    [(0, 1, "1e-300"), (1, 2, 1), (2, 3, "1e300")]):
            n = max(max(u, v) for u, v, _ in res) + 1
            for b in (0, Fraction(1, 10**400), 0.1, 1 - Fraction(1, 10**400)):
                with self.subTest(n=n, b=b):
                    self.check(n, res, [], [0, n - 1], b)

    def test_bridge_parallel_multiport_and_stub(self):
        res = [(0, 1, 1), (0, 1, 3), (0, 2, 2), (1, 3, 2), (2, 3, 1),
               (1, 2, 1), (1, 4, 9), (2, 5, "0.25")]
        cap = [(0, 1, 1e-12), (1, 4, 2e-12), (2, 5, 3e-12)]
        for ports in ([0, 3], [5, 0, 3], [3, 5, 0]):
            for b in (0, 0.01, Fraction(1, 10), 0.5, 1 - Fraction(1, 10**30)):
                self.check(6, res, cap, ports, b)

    def test_high_contrast_refine_and_contractions(self):
        res = [(0, 1, 1), (1, 2, 1), (0, 2, 2**199),
               (2, 3, 2**199), (1, 3, 1), (3, 4, 2**199)]
        for b in (0, 1e-12, 0.25, 0.75):
            self.check(5, res, [], [4, 0, 2], b)


if __name__ == "__main__":
    unittest.main()
