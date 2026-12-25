from fractions import Fraction as F
import heapq, time

def _load(net, ports):
    n, res, caps = net
    C, adj, gnd, keep = [F(0)]*(n+1), [{} for _ in range(n+1)], [], set(ports)
    if not keep or any(not 1 <= p <= n for p in keep):
        raise ValueError("bad ports")
    for i, j, r in res:
        r = F(r)
        if r <= 0: raise ValueError("R must be positive")
        if i == 0 or j == 0:
            if (i or j) not in keep:
                raise ValueError("grounded R must be at a port")
            gnd.append((i, j, r)); continue
        if i == j or j in adj[i]: raise ValueError("not a tree")
        adj[i][j] = adj[j][i] = r
    for i, j, c in caps:
        c = F(c)
        if (i and j) or not (i or j) or c < 0:
            raise ValueError("need nonnegative grounded C")
        C[i or j] += c
    seen, stack = {1}, [1]
    while stack:
        for v in adj[stack.pop()]:
            if v not in seen: seen.add(v); stack.append(v)
    if len(seen) != n or sum(map(len, adj)) != 2*(n-1):
        raise ValueError("not a tree")
    return n, adj, C, gnd, keep

def _ticer2(n, adj, C, keep, hi, theta):
    total = sum(C)
    bits = (total.numerator.bit_length() - total.denominator.bit_length()
            - 96) if total else 0
    grid = F(2)**bits          # bounds denominators; total C stays exact
    alive, ver, heap = [True]*(n+1), [0]*(n+1), []
    def push(u):
        ver[u] += 1
        if u in keep or len(adj[u]) > 2: return
        r = list(adj[u].values())
        rp = r[0] if len(r) == 1 else r[0]*r[1]/(r[0]+r[1])
        tau = C[u]*rp
        if hi*tau <= theta:
            heapq.heappush(heap, (float(tau), u, ver[u]))
    for u in range(1, n+1): push(u)
    while heap:
        _, u, k = heapq.heappop(heap)
        if k != ver[u]: continue
        ver[u] += 1
        nb = list(adj[u].items())
        if len(nb) == 1:
            C[nb[0][0]] += C[u]
        else:
            (v, a), (w, b) = nb
            s = grid*((C[u]*b/(a+b))//grid)
            C[v] += s; C[w] += C[u]-s
            adj[v][w] = adj[w][v] = a+b
        for v, _r in nb: del adj[v][u]
        adj[u].clear(); C[u] = F(0); alive[u] = False
        for v, _r in nb: push(v)
    return adj, C, [u for u in range(1, n+1) if alive[u]]

def _rcontract(n, adj, C, keep, limit):
    root, span = list(range(n+1)), [F(0)]*(n+1)
    port = [u in keep for u in range(n+1)]
    def find(u):
        while root[u] != u:
            root[u] = root[root[u]]; u = root[u]
        return u
    left = []
    for r, u, v in sorted((r, u, v) for u in range(1, n+1)
                          for v, r in adj[u].items() if u < v):
        a, b = find(u), find(v)
        s = span[a]+span[b]+r
        if s <= limit and not (port[a] and port[b]):
            if port[b]: a, b = b, a
            root[b] = a; span[a] = s
            C[a] += C[b]; C[b] = F(0)
        else:
            left.append((u, v, r))
    out = [{} for _ in range(n+1)]
    for u, v, r in left:
        a, b = find(u), find(v)
        out[a][b] = out[b][a] = r
    return out, C, [u for u in range(1, n+1) if find(u) == u]

def reduce(net, ports, hi, method, threshold):
    """ticer2: threshold=theta (dimensionless); rcontract: ohms."""
    n, adj, C, gnd, keep = _load(net, ports)
    hi, t = F(hi), F(threshold)
    if hi < 0 or t < 0: raise ValueError("negative hi/threshold")
    if method == "ticer2":
        adj, C, live = _ticer2(n, adj, C, keep, hi, t)
    elif method == "rcontract":
        adj, C, live = _rcontract(n, adj, C, keep, t)
    else:
        raise ValueError("unknown method")
    m = {u: k for k, u in enumerate(live, 1)}; m[0] = 0
    res = [(m[i], m[j], r) for i, j, r in gnd]
    res += [(m[u], m[v], r) for u in live for v, r in adj[u].items() if u < v]
    caps = [(m[u], 0, C[u]) for u in live if C[u]]
    return (len(live), res, caps), [m[p] for p in ports]
