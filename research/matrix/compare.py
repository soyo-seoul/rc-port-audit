import csv,sys
from collections import Counter
def read(path):
    with open(path,encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    data={(x['id'],x['method']):(x['n'],x['p'],x['order'],x['status']) for x in rows}
    if len(data)!=468 or len(rows)!=468:
        raise ValueError('expected 468 distinct tests')
    return data
r=read(sys.argv[1])
if r!=read('AE-reviewed.csv'):
    raise ValueError('decision or dimension mismatch')
print(Counter(x[-1] for x in r.values()))
