"""Synthetic timings and certification counts, including all preprocessing and exact work."""
from statistics import median
from time import perf_counter
from benchmark import cases, reduce_dc, audit
from rc_port_audit.filter_neon import reduce_certified as neon
from rc_port_audit.filter_opus import reduce_certified as opus


def run(repeats=3):
    print("shape,n,ports,budget,remaining,method,median_ms,accepted,rejected,fallback")
    for shape, args in cases():
        methods = {"baseline": reduce_dc, "neon": neon, "opus": opus}
        times = {name: [] for name in methods}
        counts = {}
        baseline = None
        order = list(methods)
        for _ in range(repeats):
            for name in order:
                stats = {}
                start = perf_counter()
                out = methods[name](*args, **({} if name == "baseline" else {"stats": stats}))
                times[name].append(1000 * (perf_counter() - start))
                if baseline is None:
                    baseline = out
                    report = audit(*args, out)
                    if not report["ok"]:
                        raise AssertionError(report["errors"])
                if out != baseline or counts.setdefault(name, stats) != stats:
                    raise AssertionError((name, shape))
            order = order[1:] + order[:1]
        for name, measurements in times.items():
            print(shape, args[0], len(args[3]), float(args[4]), baseline["n"], name,
                  round(median(measurements), 3),
                  *(counts[name].get(k, "") for k in ("accepted", "rejected", "fallback")),
                  sep=",", flush=True)


if __name__ == "__main__":
    run()
