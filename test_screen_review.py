import random, unittest
from fractions import Fraction as F
import scale_screen as ss

class TestScaleScreen(unittest.TestCase):
    batch = False
    def _check_seq(self, net, terms, beta, cands):
        Ro = ss.all_pairs(net, terms)
        flt = ss.ShortFilter(net.copy(), terms, beta, batch=self.batch)
        for u, v in cands:
            got = flt.propose(u, v)
            exp = ss._exhaustive(flt.net, terms, beta, Ro, u, v)
            self.assertEqual(got[0], exp[0], (beta, u, v, got, exp))
            if got[0]: flt.commit(u, v)
            else:
                s, t = got[1]; q = flt.net.copy(); q.contract(u, v)
                self.assertLess(ss.reff(q, s, t), (1 - beta) * Ro[(min(s, t), max(s, t))])
        for (s, t), r in ss.all_pairs(flt.net, terms).items():
            self.assertEqual(Ro[(s, t)] - flt._drop(s, t), r)
    def test_random_edge_and_nonedge(self):
        rng = random.Random(42)
        for beta in (F(0), F(1, 5), F(1, 2), F(3, 4), F(1)):
            for _ in range(12):
                n = rng.randrange(4, 8); net = ss._rnd(rng, n)
                terms = rng.sample(range(n), rng.randrange(2, n + 1))
                cands = [(rng.randrange(n), rng.randrange(n)) for _ in range(n + 4)]
                self._check_seq(net, terms, beta, cands)
    def test_exact_tie_and_multi_commit(self):
        path = ss.Net(4, [(0, 1, 1), (1, 2, 1), (2, 3, 1)])
        self._check_seq(path, [0, 3], F(1, 3), [(0, 1), (1, 2), (2, 3)])
        cyc = ss.Net(6, [(i, (i + 1) % 6, 1) for i in range(6)])
        self._check_seq(cyc, [0, 1, 3, 4], F(1, 2), [(1, 2), (4, 5), (0, 1), (2, 3), (0, 3)])
    def test_precontracted_false_accept(self):
        net = ss.Net(5, [(0, 3, 1), (3, 1, 100), (1, 2, 1), (2, 4, 1)])
        net.contract(3, 0)
        self._check_seq(net, [0, 1, 2, 4], F(1, 2), [(3, 1)])
    def test_stale_commit_and_disconnected(self):
        flt = ss.ShortFilter(ss.Net(3, [(0, 1, 1), (1, 2, 1)]), [0, 2], F(3, 4))
        self.assertTrue(flt.propose(0, 1)[0]); flt.commit(0, 1)
        with self.assertRaises(Exception): flt.commit(0, 1)
        with self.assertRaises(Exception): ss.reff(ss.Net(2, []), 0, 1)

class TestBatchScreen(TestScaleScreen):
    batch = True

if __name__ == "__main__":
    unittest.main()
