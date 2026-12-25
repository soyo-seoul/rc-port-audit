"""Exact rational continuous-band RC impedance comparator (band.py)."""
from fractions import Fraction
from math import isqrt

def _rat(x, pos=False):
    if isinstance(x, (bool, float)) or not isinstance(x, (int, str, Fraction)):
        raise ValueError("Exact rational input required")
    try:
        v = Fraction(x)
    except ZeroDivisionError as exc:
        raise ValueError('zero denominator') from exc
    if pos and v <= 0:
        raise ValueError("Strictly positive value required")
    return v

def sqrt_bounds(q, bits=40):
    if q == 0:
        return Fraction(0), Fraction(0)
    n, d = q.numerator, q.denominator
    s = 1 << (max(0, (d.bit_length() - n.bit_length() + 1) // 2) + bits)
    a = n * s * s
    k = isqrt(a // d)
    lo = Fraction(k, s)
    return lo, lo if k * k * d == a else Fraction(k + 1, s)

class QC:
    __slots__ = ("r", "i")
    def __init__(self, r, i=0): self.r, self.i = Fraction(r), Fraction(i)
    def __add__(self, o): return QC(self.r + o.r, self.i + o.i)
    def __sub__(self, o): return QC(self.r - o.r, self.i - o.i)
    def __mul__(self, o):
        return QC(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
    def __truediv__(self, o):
        d = o.norm2()
        return QC((self.r * o.r + self.i * o.i) / d, (self.i * o.r - self.r * o.i) / d)
    def scale(self, s): return QC(self.r * s, self.i * s)
    def norm2(self): return self.r * self.r + self.i * self.i

def assemble(n_nodes, resistors, capacitors):
    if not isinstance(n_nodes, int) or isinstance(n_nodes, bool) or n_nodes < 1:
        raise ValueError("n_nodes must be a positive int")
    G = [[Fraction(0)] * n_nodes for _ in range(n_nodes)]
    C = [[Fraction(0)] * n_nodes for _ in range(n_nodes)]
    for mat, elems, inv in ((G, resistors, True), (C, capacitors, False)):
        for u, v, val in elems:
            if any(isinstance(t, bool) or not isinstance(t, int) for t in (u, v)):
                raise ValueError("Node indices must be ints")
            if not (0 <= u <= n_nodes and 0 <= v <= n_nodes) or u == v:
                raise ValueError("Invalid branch terminals")
            y = 1 / _rat(val, True) if inv else _rat(val, True)
            if u: mat[u - 1][u - 1] += y
            if v: mat[v - 1][v - 1] += y
            if u and v: mat[u - 1][v - 1] -= y; mat[v - 1][u - 1] -= y
    return G, C
