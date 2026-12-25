from t_data import *
from aa_base import reduce
from t_observe import obs
import z_neon,t_opus,time
clock=time.perf_counter
def run(arg):
    line,method,t=arg
    row=json.loads(line);n,r,c=row['a'];p=row['p']
    edges=lambda es:[(u,v,F(z)) for u,v,z in es]
    a=n,edges(r),edges(c)
    start=clock()
    if method=='scalar':
        s=reduce_ac(a,p,HI,TOL)
        b,q=s['net'],s['ports']
    else:b,q=reduce(a,p,HI,method,t)
    gen=clock()-start
    assert len(q)==len(p)==len(set(q))
    out=[row['id'],n,len(p),method,t,b[0],round(gen,6)]
    sample=max(obs(dict(a=a,b=b,p=p,q=q),HI*k/8) for k in range(9))
    out.append(sample)
    for cert in (t_opus,z_neon):
        start=clock();d=cert.certify(a,b,p,q,HI,TOL)
        out+=[d['status'],float(d['upper']) if d.get('upper') is not None else '',round(clock()-start,6),d['reason']]
    return out
if __name__=='__main__':
    prefix='extra-' if '--extra' in sys.argv else ''
    lines=(ROOT/'AA-inputs'/(prefix+'nets.jsonl')).read_text().splitlines()
    with open(prefix+'AA-bench.csv','w',newline='') as f,Pool(4) as pool:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('id n p method threshold m gen_s sample T T_upper T_s T_reason Z Z_upper Z_s Z_reason'.split())
        for r in pool.imap_unordered(run,[(x,k,t) for x in lines[::-1] for k,t in [('ticer2','0.05'),('rcontract','1'),('scalar','')]]):
            w.writerow(r);f.flush();print(*r[:6],r[8],r[12],r[14],flush=True)
