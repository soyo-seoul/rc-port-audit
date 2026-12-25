import random
import unittest
from decimal import Decimal
from fractions import Fraction as F
from rc_port_audit.oracle import audit, exact_ports
from rc_port_audit.reducer import reduce_dc

def value(rng):
    k = rng.randint(1, 999)
    return rng.choice([k, k / 100, k * 1e-12, Decimal(k) / 1000, f"{k}/7", F(k, 13)])

def make_case(rng):
    n = rng.randint(2, 8)
    pairs = [(rng.randrange(v), v) for v in range(1, n)]
    pairs += [tuple(rng.sample(range(n), 2)) for _ in range(rng.randint(0, n))]
    res = [(u, v, value(rng)) for u, v in pairs]
    cap = [(*rng.sample(range(n), 2), value(rng)) for _ in range(rng.randint(0, n))]
    ports = rng.sample(range(n), rng.randint(2, min(n, 4)))
    return n, res, cap, ports, rng.choice([0, 0.05, "1/10", Decimal("0.3"), F(2, 3)])

class IntegrationTests(unittest.TestCase):
    def test_random_differential(self):
        rng, lossy = random.Random(20261225), 0
        for i in range(200):
            n, res, cap, ports, budget = case = make_case(rng)
            with self.subTest(i=i, case=case):
                out, limit = reduce_dc(*case), F(str(budget))
                m, k, before = out["mapping"], out["n"], out["before"]
                key = {(a, b): tuple(sorted((m[a], m[b]))) for a, b in before}
                self.assertEqual(before, exact_ports(n, res, ports))
                small = exact_ports(k, out["resistors"], out["ports"])
                self.assertEqual(out["after"], {p: small[key[p]] for p in before})
                self.assertEqual(out["resistors"], [(m[u], m[v], w) for u, v, w in res if m[u] != m[v]])
                rep = audit(*case, out)
                self.assertTrue(rep["ok"], rep["errors"])
                worst = rep["max_rel_error"]
                self.assertTrue(audit(*case[:4], worst, out)["ok"])
                if worst:
                    lossy += 1
                    self.assertFalse(audit(*case[:4], worst * F(999, 1000), out)["ok"])
                p = min(before)
                forged = {**out["after"], p: out["after"][p] * (1 + F(1, 10**30))}
                self.assertFalse(audit(*case, {**out, "after": forged})["ok"])
                if out["capacitors"]:
                    self.assertFalse(audit(*case, {**out, "capacitors": out["capacitors"][1:]})["ok"])
                for keep, drop in {tuple(sorted(e[:2])) for e in out["resistors"]}:
                    if drop >= len(ports):  # reduced ports are 0..len(ports)-1
                        f = [keep if x == drop else x - (x > drop) for x in range(k)]
                        t = exact_ports(k - 1, [(f[u], f[v], w) for u, v, w in out["resistors"] if f[u] != f[v]], out["ports"])
                        self.assertTrue(any(before[q] - t[key[q]] > limit * before[q] for q in before))
        self.assertGreater(lossy, 0)
    def test_huge_exact_report(self):
        case = (2, [(0, 1, Decimal("1e-5000"))], [], [0, 1], 0)
        self.assertTrue(audit(*case, reduce_dc(*case))["ok"])
