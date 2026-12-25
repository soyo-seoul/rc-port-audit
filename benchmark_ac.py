"""Reproduce the AC tree experiments with optional ngspice replay."""
import argparse
import csv
import hashlib
import math
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

from rc_port_audit import spef_ac as sp

HI = 6_300_000_000
TOL = F(1, 10)


def extracted(folder):
    with open(Path(__file__).parent / 'benchmarks/sources.csv', encoding='utf-8-sig') as f:
        for item in csv.DictReader(f):
            path = folder / item['file']
            if hashlib.sha256(path.read_bytes()).hexdigest() != item['sha256']:
                raise ValueError('unexpected input digest: ' + path.name)
            data = sp.read_spef(path)
            for name, rec in data['nets'].items():
                pins = [(sp.resolve(data, x[1]), x[0], x[2]) for x in rec['*CONN']
                        if x[0] in ('*P', '*I')]
                ports = sorted(set(x for x, _, _ in pins))
                if not 2 <= len(ports) <= 8 or not 3 <= len(rec['*RES']) <= 44:
                    continue
                drivers = {x for x, k, d in pins if (k, d) in (('*I','O'),('*P','I'))}
                if len(drivers) != 1:
                    raise ValueError('expected a unique drive')
                drive = drivers.pop()
                others = [x for x in ports if x != drive]
                n, r, c, ids = sp.build(data, name, drive, others[0])
                if not 4 <= n <= 45:
                    continue
                if len(r) != n or any(u and v for u,v,_ in c):
                    raise ValueError('expected a grounded-capacitance tree')
                distances = {1:F(0)}
                for _ in range(n):
                    for i,j,x in r[:-1]:
                        if i in distances:
                            distances.setdefault(j, distances[i]+x)
                        if j in distances:
                            distances.setdefault(i, distances[j]+x)
                if len(distances) != n:
                    raise ValueError('disconnected input')
                p = [1] + [ids[x] for x in others]
                r[-1] = (max(p[1:], key=distances.get), 0, F(50))
                yield path.name, (n, r, c), p


def synthetic(n, fork=False):
    # Fixed total wire resistance and capacitance across resolutions.
    r = [(i//2 if fork else i-1, i, F(100,n-1)) for i in range(2,n+1)]
    c = [(i,0,F(1,10**13*n)) for i in range(1,n+1)]
    return ('binary' if fork else 'chain'), (n,r+[(n,0,F(50))],c), [1,n]


def scale_cases():
    for n in (100,1000,10000):
        for fork in (False,True):
            name,a,p = synthetic(n,fork)
            yield name,a,p
            if n==10000:
                pins = [1+(n-1)*i//63 for i in range(64)]
                yield name+'64',a,pins
                # Vary decimal values without assuming arbitrary rational bit costs.
                r = [(u,v,F(1+(i*17)%19,1000)) for i,(u,v,_) in enumerate(a[1][:-1])]
                c = [(i,0,F(1+(i*7)%19,10**18)) for i in range(1,n+1)]
                yield name+'64-varied',(n,r+[(n,0,F(50))],c),pins


def simulate(a,b):
    lines = ['* Driving impedance comparison, one ampere AC']
    for label, (_,r,c) in zip('ab',(a,b)):
        def node(i):
            return label+str(i) if i else '0'
        for kind,edges in [('R',r),('C',c)]:
            for j,(u,v,x) in enumerate(edges):
                lines.append(f'{kind}{label}{j} {node(u)} {node(v)} {float(x):.17g}')
        lines.append(f'I{label} 0 {node(1)} DC 0 AC 1')
    lines.extend(['.save v(a1) v(b1)', '.ac dec 10 1 1e9','.end'])
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        (path/'check.cir').write_text('\n'.join(lines)+'\n',encoding='ascii')
        subprocess.run(['ngspice','-n','-b','-r','check.raw','check.cir'],cwd=d,
                       check=True,capture_output=True,timeout=120)
        samples = [sp.read_raw(path/'check.raw',v) for v in ('v(a1)','v(b1)')]
    if any(len(s)!=91 or any(not math.isclose(h,10**(j/10),rel_tol=1e-7)
            or not math.isfinite(abs(z)) or abs(z)==0 for j,(h,z) in enumerate(s)) for s in samples):
        raise ValueError('invalid ngspice result')
    return max(abs(y/x-1) for (_,x),(_,y) in zip(*samples))


def run(cases, spice=False):
    from rc_port_audit.ac import reduce_ac, certify_exact
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['source','index','nodes','ports','output','tries','status','method','exact','spice_max'])
    for j,(name,a,p) in enumerate(cases):
        out = reduce_ac(a,p,HI,TOL)
        b = out['net']
        exact = 'skipped'
        if a[0]<=12:
            exact = certify_exact(a,b,0,HI,TOL)['status']
            if exact!='PASS':
                raise ValueError(f'cross-check failed at {j}')
        err = simulate(a,b) if spice else None
        if spice and err > float(TOL)+1e-7:
            raise ValueError(f'simulation exceeds tolerance at {j}')
        writer.writerow([name,j,a[0],len(p),b[0],len(out['attempts']),out['status'],
                         out['certificate'].get('method','identity'),exact,
                         f'{err:.8g}' if spice else ''])


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--spef',type=Path,help='folder holding all three pinned files')
    parser.add_argument('--spice',action='store_true',help='run ngspice from PATH')
    args = parser.parse_args()
    cases = extracted(args.spef) if args.spef else scale_cases()
    run(cases,args.spice)
