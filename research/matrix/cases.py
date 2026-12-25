import json
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
def load(line):
    row=json.loads(line);n,r,c=row['a']
    edges=lambda es:[(u,v,F(z)) for u,v,z in es]
    return row['id'],(n,edges(r),edges(c)),row['p']
def physical():
    for prefix in ['','extra-']:
        for line in (ROOT/'AA-inputs'/(prefix+'nets.jsonl')).read_text().splitlines():
            if json.loads(line)['id'].startswith(('RAM','mgmt','caravel')):yield line
