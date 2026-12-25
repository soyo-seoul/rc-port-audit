import random
import unittest
from fractions import Fraction as F
from rc_port_audit.filter_neon import reduce_certified
from rc_port_audit.reducer import reduce_dc


class PeerEdgeTests(unittest.TestCase):
    def same(self, n, res, ports, b, want=None):
        st = {}
        got = reduce_certified(n, res, [], ports, b, stats=st)
        self.assertEqual(got, reduce_dc(n, res, [], ports, b))
        if want is not None:
            self.assertEqual((st["accepted"], st["rejected"], st["fallback"]), want)

    def test_extreme(self):
        for s in (F(10)**500, F(1, 10**500)):
            r = [(0, 1, s), (1, 2, 100 * s)]
            self.same(3, r, [0, 2], 0.05, (1, 0, 0))
            self.same(3, r, [0, 2], 0.005, (0, 2, 0))
        r = [(0, 1, "1e-350"), (1, 2, "1e350")]
        self.same(3, r, [0, 2], 0.5, (0, 0, 1))
        r = [(0, 1, 1), (1, 2, 10)]
        self.same(3, r, [0, 2], 1 - F(1, 10**350), (0, 0, 1))

    def test_budget_plus_minus_tiny(self):
        r, q = [(0, 1, 1), (1, 2, 3)], F(1, 4)
        self.same(3, r, [2, 0], q, (0, 0, 1))
        for d in (F(1, 10**30), F(1, 2**1100)):
            self.same(3, r, [2, 0], q - d, (0, 1, 1))
            self.same(3, r, [2, 0], q + d, (0, 0, 1))
        self.same(3, r, [2, 0], q - F(1, 2**40), (0, 2, 0))
        self.same(3, r, [2, 0], q + F(1, 2**40), (1, 0, 0))
        for b in (0, 5e-324, "1e-30"):
            self.same(3, [(0, 1, 1), (1, 2, 1)], [0, 1], b, (0, 0, 1))

    def test_fill_underflow_at_span_2_1000(self):
        big, small = F(2)**500, F(1, 2**500)
        r = [(2, 3, small), (5, 3, small), (0, 3, big), (1, 3, big), (0, 4, 1)]
        self.same(6, r, [2, 5, 0, 1], F(1, 10), (0, 4, 1))

    def test_random_at_exact_boundaries(self):
        rng = random.Random(7)
        for _ in range(30):
            n, e = rng.randint(3, 8), rng.choice([1, 12, 300])
            pairs = [(rng.randrange(i), i) for i in range(1, n)]
            pairs += [tuple(rng.sample(range(n), 2)) for _ in range(n)]
            r = [(u, v, rng.randint(1, 9) * F(10)**rng.randint(-e, e)) for u, v in pairs]
            ports = rng.sample(range(n), rng.randint(2, n))
            out = reduce_dc(n, r, [], ports, 0.3)
            b = max(1 - out["after"][k] / x for k, x in out["before"].items())
            for d in (0, F(1, 2**60), -F(1, 2**60), F(1, 10**40), -F(1, 10**40)):
                if b + d >= 0:
                    self.same(n, r, ports, b + d)
