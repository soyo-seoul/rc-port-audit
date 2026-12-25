"""Exact maximum-cardinality contraction of resistor trees (stdlib, Python 3.9+)."""
import itertools
import math
import random
import unittest
from fractions import Fraction


def optimize_tree(n, resistors, ports, budget):
    """Contract as many edges as possible; no port-port path loses more than budget.
    resistors: list of (u, v, ohms) on vertices 0..n-1; budget: beta in [0, 1).
    Returns {'count': k, 'indices': sorted positions in resistors to contract}.
    """
    beta = Fraction(str(budget))
    ohms = [Fraction(str(r)) for _, _, r in resistors]
    ports = set(ports)
    if not 0 <= beta < 1:
        raise ValueError("budget must satisfy 0 <= beta < 1")
    if n < 1 or len(ohms) != n - 1 or any(r <= 0 for r in ohms):
        raise ValueError("a tree needs exactly n-1 positive resistors")
    if not ports.union(*((u, v) for u, v, _ in resistors)) <= set(range(n)):
        raise ValueError("vertex labels must lie in 0..n-1")

    adjacency = [[] for _ in range(n)]
    for i, (u, v, _) in enumerate(resistors):
        adjacency[u].append((v, i))
        adjacency[v].append((u, i))
    root = min(ports, default=0)
    order, up = [root], {root: None}  # up[v] = (parent, edge index)
    for v in order:
        for w, i in adjacency[v]:
            if w not in up:
                up[w] = (v, i)
                order.append(w)
    if len(order) != n:
        raise ValueError("resistors must form a connected tree")

    # Integer multiples of the signed edge weight (contracted - beta) * ohms.
    scale = math.lcm(*(r.denominator for r in ohms))
    size = [int(r * scale) for r in ohms]
    keep = [-beta.numerator * s for s in size]
    drop = [(beta.denominator - beta.numerator) * s for s in size]

    # table[v][k] = (least possible worst excess at v, witness) with k contractions;
    # None marks a branch without ports.  Excesses are nondecreasing in k.
    table = [[(0, None)] if v in ports else None for v in range(n)]
    chosen = []
    for v in reversed(order[1:]):
        parent, i = up[v]
        below, here, table[v] = table[v], table[parent], None
        if below is None:  # edge on no port-port path: free
            chosen.append(i)
            continue
        kept = [(x + keep[i], w) for x, w in below]
        cut = [(x + drop[i], (i, w)) for x, w in below]
        middle = [min(pair, key=lambda state: state[0]) for pair in zip(kept[1:], cut)]
        lifted = kept[:1] + middle + cut[-1:]
        if here is None:
            table[parent] = lifted
            continue
        merged = [None] * (len(here) + len(lifted) - 1)
        for a, (x, s) in enumerate(here):
            for b, (y, t) in enumerate(lifted):
                if x + y > 0:  # a cross pair is over budget; larger b cannot help
                    break
                worst = max(x, y)
                if merged[a + b] is None or worst < merged[a + b][0]:
                    merged[a + b] = (worst, (s, t))
        table[parent] = [state for state in merged if state is not None]

    stack = [table[root][-1][1]] if ports else []
    while stack:
        item = stack.pop()
        if isinstance(item, tuple):
            stack.extend(item)
        elif item is not None:
            chosen.append(item)
    return {'count': len(chosen), 'indices': sorted(chosen)}


def pair_rules(resistors, ports, budget):
    """Oracle independent of the DP: ({path edge: ohms}, allowed loss) per port pair."""
    rules, ports = [], sorted(set(ports))
    for p in ports:
        trail, queue = {p: {}}, [p]
        for x in queue:
            for i, (u, v, r) in enumerate(resistors):
                if x in (u, v) and u + v - x not in trail:
                    trail[u + v - x] = {**trail[x], i: Fraction(str(r))}
                    queue.append(u + v - x)
        rules += [(trail[q], Fraction(str(budget)) * sum(trail[q].values()))
                  for q in ports if q > p]
    return rules


def feasible(rules, chosen):
    return all(sum(r for i, r in path.items() if i in chosen) <= limit
               for path, limit in rules)


def brute_force(m, rules):
    return next(k for k in range(m, -1, -1)
                for c in itertools.combinations(range(m), k) if feasible(rules, set(c)))


def spider(arms):
    """Port 0 -2- hub 1; every arm is hub -3- middle -5- port."""
    resistors, ports = [(0, 1, 2)], [0]
    for middle in range(2, 2 * arms + 2, 2):
        resistors += [(1, middle, 3), (middle, middle + 1, 5)]
        ports.append(middle + 1)
    return 2 * arms + 2, resistors, ports


def random_instance(rng, n):
    label, reach, resistors = rng.sample(range(n), n), rng.choice((1, 2, n)), []
    for v in range(1, n):
        ends = [label[v], label[rng.randrange(max(0, v - reach), v)]]
        rng.shuffle(ends)
        resistors.append((*ends, Fraction(rng.randint(1, 12), rng.randint(1, 5))))
    rng.shuffle(resistors)
    return resistors, rng.sample(range(n), rng.randint(0, n)), Fraction(rng.randint(0, 19), 20)


class OptimizeTreeTest(unittest.TestCase):
    def verify(self, n, resistors, ports, budget, expected=None):
        answer = optimize_tree(n, resistors, ports, budget)
        rules = pair_rules(resistors, ports, budget)
        if expected is None:
            expected = brute_force(len(resistors), rules)
        self.assertEqual(answer['count'], expected)
        self.assertEqual(len(set(answer['indices'])), expected)
        self.assertTrue(feasible(rules, set(answer['indices'])))
        return answer['indices']

    def test_random_trees_match_brute_force(self):
        rng = random.Random(20261225)
        for _ in range(400):
            n = rng.randint(1, 8)
            resistors, ports, budget = random_instance(rng, n)
            with self.subTest(resistors=resistors, ports=ports, budget=budget):
                self.verify(n, resistors, ports, budget)

    def test_smallest_first_greedy_is_arbitrarily_bad(self):
        for arms in (2, 3, 25):
            n, resistors, ports = spider(arms)
            rules, greedy = pair_rules(resistors, ports, 0.4), set()
            for i in sorted(range(n - 1), key=lambda i: resistors[i][2]):
                if feasible(rules, greedy | {i}):
                    greedy.add(i)
            self.assertEqual(greedy, {0})
            best = self.verify(n, resistors, ports, 0.4, None if arms < 4 else arms)
            self.assertEqual(best, list(range(1, 2 * arms, 2)))

    def test_exact_ties_and_signed_slack(self):
        decimals = [(0, 1, 0.1), (1, 2, 0.2), (2, 3, 0.7)]
        self.assertEqual(self.verify(4, decimals, [0, 3], 0.3), [0, 1])
        self.assertEqual(self.verify(3, [(0, 1, 1), (1, 2, 9)], [0, 2], '1/10'), [0])

    def test_free_edges_and_unmergeable_ports(self):
        tree = [(0, 1, 3), (1, 2, 1), (1, 3, 2), (3, 4, 5)]
        self.assertEqual(optimize_tree(1, [], [0], 0), {'count': 0, 'indices': []})
        for ports, best in (([], [0, 1, 2, 3]), ([3], [0, 1, 2, 3]), ([0, 2], [2, 3])):
            self.assertEqual(self.verify(5, tree, ports, 0), best)
        self.assertEqual(self.verify(5, tree, range(5), 0.99), [])

    def test_larger_trees_do_not_depend_on_the_root(self):
        rng = random.Random(7)
        for _ in range(10):
            resistors, ports, budget = random_instance(rng, 40)
            count = optimize_tree(40, resistors, ports, budget)['count']
            move = rng.sample(range(40), 40)
            moved = [(move[u], move[v], r) for u, v, r in resistors]
            self.verify(40, moved, [move[p] for p in ports], budget, count)

    def test_deep_path_without_recursion(self):
        path = [(v, v + 1, 1) for v in range(1199)]
        self.assertEqual(optimize_tree(1200, path, [0, 1199], 0.5)['count'], 599)

    def test_invalid_input(self):
        triangle = [(0, 1, 1), (1, 2, 1), (2, 0, 1)]
        for case in ((2, [(0, 1, 1)], [0], 1), (2, [(0, 1, 0)], [0], 0),
                     (2, [(0, 2, 1)], [0], 0), (4, triangle, [0], 0)):
            with self.assertRaises(ValueError):
                optimize_tree(*case)
