from fractions import Fraction as F
import random
import unittest

from rc_port_audit.filter_opus import reduce_certified
from rc_port_audit.reducer import reduce_dc

NUDGES = [F(0)] + [F(s, 2 ** k) for k in (30, 49, 53, 80, 200) for s in (1, -1)]


def edge(u, v, ohms):
    return (u, v, ohms)


class CertifiedMatchesExact(unittest.TestCase):
    def same(self, n, res, ports, budget):
        self.assertEqual(reduce_certified(n, res, [], ports, budget),
                         reduce_dc(n, res, [], ports, budget))

    def test_scaled_near_ties(self):
        for power in (-1100, -300, 0, 300, 1100):
            for span in (1, 30, 53, 100, 199, 200, 201):
                c = F(2) ** power
                r1, r2, r3 = 3 * c / 2 ** span, c * F(5, 7), 3 * c
                before = (r1 + r2) * r3 / (r1 + r2 + r3)
                tie = 1 - r2 * r3 / (r2 + r3) / before
                res = [edge(0, 1, r1), edge(1, 2, r2), edge(0, 2, r3)]
                for nudge in NUDGES:
                    with self.subTest(power=power, span=span, nudge=nudge):
                        self.same(3, res, [0, 2], tie * (1 + nudge))

    def test_random_wide_networks(self):
        rng = random.Random(56)
        for trial in range(200):
            pairs = [(i, i + 1) for i in range(5)]
            pairs += [tuple(rng.sample(range(6), 2)) for _ in range(5)]
            res = [edge(u, v, rng.randint(1, 9) * F(2) ** rng.randint(-98, 98))
                   for u, v in pairs]
            for budget in (F(1, 10 ** 12), F(1, 20), F(1, 3)):
                with self.subTest(trial=trial, budget=budget):
                    self.same(6, res, [0, 3, 5], budget)
