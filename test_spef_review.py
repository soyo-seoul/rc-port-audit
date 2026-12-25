import contextlib, hashlib, re, tempfile, unittest
from fractions import Fraction as F
from pathlib import Path
from spef_benchmark import parse_spef

FILES = {  # sha256, *D_NET count, nets with 4..45 nodes and 2..8 ports
    "caravel_clocking.nom.spef": ("f85178921de6b44dc13ce97d2ad5f63e845e6cb369a1e3163f1cb7e6ec324b5b", 339, 110),
    "i2c.spef": ("64be075fa9558c608320cb50d746d5c7a85983fff62e5f3120d4662a27e83b1e", 945, 330),
    "user_proj_example.nom.spef": ("4a380aa57c87fc847a49d51a243b0824d9415fd38f2c647f45ce9716c769266f", 758, 140)}
HEAD = '*SPEF "a // b"\n*R_UNIT 2 KOHM // u\n*NAME_MAP\n*1 w\n*2 a\n*3 b\n*4 c\n*PORTS\n*1 I\n*D_NET *1 0\n'
RES = "*RES\n1 *2:A *1:1 0.1\n2 *1:1 *3:A 0.2\n3 *1:1 *4:A 1e-1\n*END\n"

def reference(text):  # ignores line layout; shares no code with parse_spef
    text = re.sub(r'"[^"]*"|//[^\n]*', " ", text)
    pairs = re.split(r"\s\*[A-Z]", text.split("*NAME_MAP", 1)[1], maxsplit=1)[0].split()
    nets = []
    for net, body in re.findall(r"\*D_NET\s+(\S+)(.*?)\*END", text, flags=re.S):
        conn, _, res = body.partition("*RES")
        t = res.split()
        nets.append((net, list(zip(t[1::4], t[2::4], t[3::4])), set(re.findall(r"\*[PI]\s+(\S+)", conn))))
    return dict(zip(pairs[::2], pairs[1::2])), nets

class SpefAudit(unittest.TestCase):
    def parse(self, conn):
        with tempfile.TemporaryDirectory() as d:
            (path := Path(d) / "x.spef").write_text(HEAD + conn + RES, encoding="utf-8")
            return parse_spef(path)[0]

    def test_published_files(self):
        if not any((Path("..") / f).exists() for f in FILES):
            self.skipTest("see benchmarks/README.md for external SPEF inputs")
        for fname, (sha, total, window) in FILES.items():
            with self.subTest(fname):
                path = Path("..") / fname
                self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), sha)
                text = path.read_text(encoding="utf-8")
                self.assertTrue(re.search(r"\*R_UNIT\s+1(\.0*)?\s+OHM\b", text), "unit")
                (names, ref), (got, meta) = reference(text), parse_spef(path)
                self.assertEqual((len(ref), meta["total_d"], len(got), dict(meta["losses"])), (total, total, total, {}))
                full = lambda t: re.sub(r"^\*\d+", lambda m: names[m[0]], t)
                for (net, edges, ports), x in zip(ref, got):
                    idx = {t: i for i, t in enumerate(sorted({t for e in edges for t in e[:2]}, key=full))}
                    want = sorted((*sorted((idx[u], idx[v])), F(r)) for u, v, r in edges)
                    have = sorted((*sorted((u, v)), r) for u, v, r in x["res"])
                    self.assertEqual((x["name"], x["n"], x["ports"], have),
                                     (full(net), len(idx), sorted(idx[p] for p in ports), want))
                    inner = idx.keys() - ports
                    self.assertTrue(all(re.fullmatch(re.escape(net) + r":\d+", t) for t in inner), net)
                win = [x for x in got if 4 <= x["n"] <= 45 and 2 <= len(x["ports"]) <= 8]
                self.assertEqual((len(win), sum(len(x["res"]) - x["n"] + 1 for x in win)), (window, 0))

    def test_units_names_and_indices(self):
        self.assertEqual(self.parse("*CONN\n*I *2:A I\n*I *3:A O\n*I *4:A I\n"), [
            {"name": "w", "n": 4, "ports": [0, 1, 2], "par": 0, "res": [(0, 3, 200), (3, 1, 400), (3, 2, 200)]}])

    def test_third_terminal_is_not_lost(self):  # fails on the pasted parser
        for conn in ("*CONN\n*I *2:A I\n*I *3:A O\n", "*CONN *I *4:A I\n*I *2:A I\n*I *3:A O\n"):
            with self.subTest(conn), contextlib.suppress(ValueError):
                self.assertTrue(all(len(x["ports"]) == 3 for x in self.parse(conn)))
