from t_data import ROOT,F,Path,json,csv
from rc_port_audit import spef_ac as sp
import hashlib,heapq,tempfile,collections
import sys
extra='--extra' in sys.argv
prefix='extra-' if extra else ''
base=ROOT/'AA-inputs'
def extract(f):
    head=[]; pools=[[],[]]; count=big=0; sec=''
    for line in f.open():
        if line.startswith('*D_NET '):
            count+=1; buf=[]; nr=np=0; sec=''
        if not count: head.append(line);continue
        buf.append(line)
        if line.startswith('*CONN'):sec='p'
        elif line.startswith('*RES'):sec='r'
        elif line.startswith('*CAP'):sec=''
        elif line.startswith('*END'):
            sec=''
            if np>96: big+=1
            if 2<=np<=96 and nr:
                pool=pools[np>32]
                heapq.heappush(pool,(nr,-count,''.join(buf)))
                if len(pool)>(96 if extra else 32): heapq.heappop(pool)
        elif line.strip():
            if sec=='p' and line.startswith(('*I ','*P ')):np+=1
            if sec=='r':nr+=1
    sha=hashlib.sha256(f.read_bytes()).hexdigest()
    print(f.stem,count,big,[len(x) for x in pools],flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'slice.spef'
        path.write_text(''.join(head)+''.join(x[2] for pool in pools for x in sorted(pool,reverse=True)))
        d=sp.read_spef(path)
    got=collections.Counter(); skipped=collections.Counter()
    for name,rec in d['nets'].items():
        pins=[(sp.resolve(d,x[1]),x[0],x[2]) for x in rec['*CONN'] if x[0] in ('*I','*P')]
        k=len(pins)>32
        if got[k]>=(51 if extra and not k else 1):continue
        try:
            drivers={x for x,t,z in pins if (t,z) in (('*I','O'),('*P','I'))}
            if len(drivers)!=1:raise ValueError('driver')
            drive=drivers.pop(); other=sorted(set(x for x,_,_ in pins)-{drive})
            n,r,c,ids=sp.build(d,name,drive,other[0])
            p=[1]+[ids[x] for x in other]
            if len(set(p))!=len(pins):raise ValueError('aliases')
            if len(r)!=n or any(v for u,v,z in c):raise ValueError('cycle or mutual')
            adj=collections.defaultdict(list)
            for u,v,z in r[:-1]:adj[u].append((v,z));adj[v].append((u,z))
            dist={1:F(0)}; stack=[1]
            while stack:
                u=stack.pop()
                for v,z in adj[u]:
                    if v not in dist:dist[v]=dist[u]+z;stack.append(v)
            if len(dist)!=n:raise ValueError('disconnect')
            r[-1]=(max(p,key=dist.get),0,F(50))
        except (ValueError,KeyError) as e:
            skipped[str(e)[:60]]+=1;continue
        got[k]+=1
        if extra and got[k]==1:continue
        meta=[f.stem,count,big,name,len(rec['*RES']),n,len(p),r[-1][0],sha]
        print(meta[:-1],flush=True)
        yield meta,dict(id=f.stem+str(got[k] if extra else int(k)),a=(n,r,c),p=p)
    print(skipped,flush=True)
with open(prefix+'AA-manifest.csv','w',newline='') as out, (base/(prefix+'nets.jsonl')).open('w') as data:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('design nets over96 net rawR n p load sha256'.split())
    for name in json.loads(Path('AA-sources.json').read_text(encoding='utf-8-sig')):
        if extra and name in ['aes_core','des_perf','vga_lcd']:continue
        for meta,row in extract(base/(name+'.spef')):
            w.writerow(meta);print(json.dumps(row,default=str),file=data,flush=True)
