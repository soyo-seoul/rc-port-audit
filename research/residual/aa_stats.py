import csv,statistics,collections
rows=[]
for prefix,count in [('',36),('extra-',450)]:
    data=list(csv.DictReader(open(prefix+'AA-bench.csv')))
    assert len(set((x['id'],x['method']) for x in data))==len(data)==count
    rows.extend(data)
for x in rows:
    assert x['Z']!='PASS' or float(x['sample'])<=float(x['Z_upper'])+1e-7<=.1000002
    assert not {x['T'],x['Z']}=={'FAIL','PASS'}
def report(rs):
    print('n',len(rs),'by T,Z',collections.Counter((x['T'],x['Z']) for x in rs))
    for key in ['T_s','Z_s','cascade']:
        s=[float(x[key]) if key!='cascade' else float(x['T_s'])+(float(x['Z_s']) if x['T']=='INCONCLUSIVE' else 0) for x in rs]
        print(key,round(sum(s),2),round(statistics.median(s),4))
    for method in ['ticer2','scalar','rcontract']:
        d=[x for x in rs if x['method']==method]
        print(method,len(d),sum(int(x['n']) for x in d),'unchanged',sum(x['n']==x['m'] for x in d),'removed T,Z',*[sum(int(x['n'])-int(x['m']) for x in d if x[k]=='PASS') for k in ('T','Z')], 'Z reduced',collections.Counter(x['Z'] for x in d if x['n']!=x['m']))
physical=lambda x:x['id'].startswith(('caravel','mgmt','RAM'))
for group in [list(filter(physical,rows)),[x for x in rows if not physical(x)],rows]:
    report(group)
report([x for x in rows if physical(x) and x['n']!=x['m']])
