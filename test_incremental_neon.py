import random, unittest
from rc_port_audit.incremental import _floors, _over_budget, reduce_incremental
from rc_port_audit.reducer import reduce_dc

def _brute(w, r, s, C):
    return any(r * s[i][j] < C * (w[i] - w[j]) ** 2 for i in range(len(w)) for j in range(i + 1, len(w)))

class AuditTests(unittest.TestCase):
    def test_screen_extremes_and_ties(self):
        z, s1, s2 = [[0]*3 for _ in range(3)], [[0,200,200,200],[200,0,200,99],[200,200,0,200],[200,99,200,0]], [[0,500,500,500],[500,0,48,500],[500,48,0,500],[500,500,500,0]]
        s1b = [row[:] for row in s1]; s1b[1][3] = s1b[3][1] = 100
        for w, r, C, s, want in [
            ([0,0,10,10], 1, 1, s1, True), ([0,0,10,10], 1, 1, s1b, False),
            ([-10,-3,4,10], 1, 1, s2, True), ([0,1,2], 1, 1, [[0,1,9],[1,0,9],[9,9,0]], False),
            ([5,5,5], 7, 3, z, False), ([-2,3,3], 7, 3, z, True),
        ]:
            self.assertEqual((_over_budget(w, r, s, _floors(s), C), _brute(w, r, s, C)), (want, want))
        rng = random.Random(19)
        for _ in range(150):
            k, r, C = rng.randint(2, 7), rng.randint(1, 5), rng.randint(1, 5)
            w = [rng.choice([-4, -1, 0, 0, 4, 4]) for _ in range(k)]
            s = [[0] * k for _ in range(k)]
            for i in range(k):
                for j in range(i + 1, k):
                    s[i][j] = s[j][i] = rng.choice([0, 1, 16, 64, 99])
            self.assertEqual(_over_budget(w, r, s, _floors(s), C), _brute(w, r, s, C))
    def test_differential(self):
        for args, hist in [
            ((4, [(0,1,10),(1,3,10),(0,2,10),(2,3,10),(1,2,1)], [], [3, 0], 0), [(1, 2)]),
            ((4, [(0,1,1),(1,2,1),(2,3,8)], [(0,3,1e-12)], [3, 0], "1/5"), [(0, 1), (1, 2)]),
            ((4, [(0,1,1),(1,2,1),(2,3,8)], [(0,3,1e-12)], [3, 0], "19/100"), [(0, 1)]),
        ]:
            out = reduce_incremental(*args)
            self.assertEqual((out, out["history"]), (reduce_dc(*args), hist))
        rng, vals = random.Random(23), ["1/3", "2/5", "3/7", 1, 2, 10]
        for _ in range(40):
            n = rng.randint(2, 7)
            res = [(v, rng.randrange(v), rng.choice(vals)) for v in range(1, n)] + [(*rng.sample(range(n), 2), rng.choice(vals)) for _ in range(n)]
            args = (n, res, [], rng.sample(range(n), rng.randint(2, n)), rng.choice([0, "1/7", "1/2"]))
            self.assertEqual(reduce_incremental(*args), reduce_dc(*args))
