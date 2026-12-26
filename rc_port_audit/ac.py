"""Continuous-band scalar AC reduction. See AC.md for model assumptions."""
from fractions import Fraction

from .ac_bound import certify_large
from .ac_reduce import reduce_ticer
from .exact_ac import certify_exact
from .multiport import certify_multi
from ._ac_math import _rat


def reduce_ac(a, ports, hi, tol, *, max_attempts=12):
    """Reduce against original drive impedance from DC to hi radians/s.

    Ground is 0. Drive is 1. Both R and grounded C use endpoint triples.
    The scope is "driving-point" for every outcome. A PASS certifies
    impedance at node 1 only, even when other pins are protected.
    The optional exact fallback is limited to 12 original nodes.
    """
    hi, tol = _rat(hi), _rat(tol)
    if hi < 0 or tol < 0:
        raise ValueError("hi and tol must be nonnegative")

    def check(original, trial):
        result = certify_large(original, trial, hi, tol)
        if result["status"] != "INCONCLUSIVE" or original[0] > 12:
            return dict(result, method="tree")
        return dict(certify_exact(original, trial, 0, hi, tol), method="exact")

    out = reduce_ticer(a, ports, check, max_attempts=max_attempts)
    out["scope"] = "driving-point"
    out["certificate"]["scope"] = out["scope"]
    return out
