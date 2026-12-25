import random, unittest
from fractions import Fraction as F
from rc_port_audit.inc_neon import reduce_incremental as neon
from rc_port_audit.incremental import reduce_incremental as opus
from rc_port_audit.reducer import reduce_dc

def outcome(fn, args):
    try:
        return fn(*args)
    except ValueError:
        return ValueError

class DifferentialTest(unittest.TestCase):
    def check(self, *args):
        base = outcome(reduce_dc, args)
        for fn in (neon, opus):
            self.assertEqual(outcome(fn, args), base, (fn.__module__, args))
        return base

    def test_fixed(self):
        path = [(i, i + 1, F(3, 7)) for i in range(6)]
        for budget, count in ((F(1, 3), 2), (F(1, 3) - F(1, 10**12), 1), (F(0), 0)):
            self.assertEqual(len(self.check(7, path, [], [6, 0], budget)["history"]), count)
        tree = [(4, 0, F(5, 3)), (0, 1, F(1, 7)), (1, 2, F(2, 9)), (2, 3, F(1, 7)), (4, 5, F(8, 5)), (5, 6, F(3, 11))]
        out = self.check(7, tree, [(3, 6, F(1, 2))], [4, 0], F(0))
        self.assertEqual((len(out["history"]), out["after"]), (5, out["before"]))
        self.check(3, [(0, 1, F(1)), (1, 1, F(1, 2)), (1, 2, F(1))], [], [2, 0], F(1, 4))  # self-loop policy

    def test_random(self):
        rng, deepest = random.Random(20261225), 0
        for _ in range(150):
            n, val = rng.randint(3, 10), lambda: F(rng.randint(1, 40), rng.randint(1, 40))
            res = [(i, rng.randrange(i), val()) for i in range(1, n)]
            res += [(*rng.sample(range(n), 2), val()) for _ in range(rng.randint(0, 2 * n))]
            ports = rng.sample(range(n), rng.randint(2, min(5, n)))
            ports = ports[::-1] if ports == sorted(ports) else ports
            budget = rng.choice([F(0), F(1, 97), F(1, 5), F(2, 3), F(96, 97)])
            out = self.check(n, res, [(0, n - 1, val())], ports, budget)
            deepest = max(deepest, len(out["history"]))
            self.assertTrue(all((1 - budget) * r <= out["after"][p] <= r for p, r in out["before"].items()))
        self.assertGreaterEqual(deepest, 3)
