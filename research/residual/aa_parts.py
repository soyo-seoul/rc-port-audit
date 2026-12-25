from aa_run import *
# Instrument a private in-memory copy, leave all decisions intact.
src=Path('z_neon.py').read_text(encoding='utf8')
needle='        return "OK", Fraction(ub, ctx.S), w0, None'
assert src.count(needle)==1
space={'__name__':'parts'}
exec(src.replace(needle,'''        if ub <= tol_s:
            record.append((u0+rem_a <= tol_s, u1+rem_b <= tol_s, rho < ctx.S and u1+rem_c <= tol_s))
'''+needle),space)
def replay(line):
    row=json.loads(line);n,r,c=row['a'];p=row['p']
    edges=lambda es:[(u,v,F(z)) for u,v,z in es]
    a=n,edges(r),edges(c)
    b,q=reduce(a,p,HI,'ticer2','0.05')
    space['record']=rec=[]
    d=space['certify'](a,b,p,q,HI,TOL)
    assert d['status']=='PASS' and rec and all(map(any,rec))
    return [row['id'],len(rec),*[int(all(r[j] for r in rec)) for j in range(3)],int(all(a or b for a,b,c in rec))]
if __name__=='__main__':
    ids={x['id'] for prefix in ['','extra-'] for x in csv.DictReader(open(prefix+'AA-bench.csv')) if x['method']=='ticer2' and x['T']=='INCONCLUSIVE' and x['Z']=='PASS'}
    lines=[line for prefix in ['','extra-'] for line in (ROOT/'AA-inputs'/(prefix+'nets.jsonl')).read_text().splitlines() if json.loads(line)['id'] in ids]
    assert len(lines)==len(ids)==43
    with Pool(4) as pool,open('AA-parts.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['id','bands','A','B','C','A_or_B'])
        for r in pool.imap_unordered(replay,lines):w.writerow(r);f.flush()
