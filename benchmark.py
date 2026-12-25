"""Run from the repository root. Synthetic timings include setup, exclude audit."""
from fractions import Fraction
from statistics import median
from time import perf_counter
from rc_port_audit import reduce_dc, audit
from rc_port_audit.incremental import reduce_incremental
from rc_port_audit.inc_neon import reduce_incremental as direct

def cases():
    for size in (4, 6, 8):
        n = size**2
        mesh = [(i, j, 1 + (13*i + 7*j) % 9) for i in range(n)
                for j in (i+1, i+size) if j < n and (j != i+1 or j % size)]
        ports = [0, size-1, n-size, n-1]
        for budget in (Fraction(1,100), Fraction(1,5)):
            yield "mesh", (n, mesh, [], ports, budget)
    yield "chain", (64, [(i,i+1,1) for i in range(63)], [], [0,63], Fraction(1,10))
    yield "many_ports", (36, [(i,i+1,1) for i in range(35)], [], list(range(0,36,2)), Fraction(1,10))
    yield "mixed", (20, [(i,i+1,10007+30*i) for i in range(19)], [], [0,19], Fraction(1,10))
    yield "star", (64, [(0,i,1) for i in range(1,64)], [], [1,2,3,4], Fraction(0))

def run(methods, repeats=3):
    print("shape,n,ports,budget,remaining,max_loss," + ",".join(name+"_ms" for name in methods))
    for shape, args in cases():
        samples = {k: [] for k in methods}
        expected = None
        order = list(methods)
        for i in range(repeats):
            for name in order:
                start = perf_counter()
                out = methods[name](*args)
                samples[name].append((perf_counter()-start)*1000)
                if expected is None:
                    expected = out
                    report = audit(*args, out)
                    if not report["ok"]:
                        raise AssertionError(report["errors"])
                if out != expected:
                    raise AssertionError((shape, name))
            order = order[1:]+order[:1]
        print(shape,args[0],len(args[3]),float(args[4]),out["n"],round(float(report["max_rel_error"]),8),
              *(round(median(ts),3) for ts in samples.values()),sep=",",flush=True)

if __name__ == "__main__":
    run({"baseline":reduce_dc, "screened":reduce_incremental, "direct":direct})
