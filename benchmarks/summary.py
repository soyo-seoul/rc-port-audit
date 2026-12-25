from pathlib import Path
import csv
for b in ['0.01','0.10']:
    allrows=[]
    for p in sorted(Path(__file__).parent.glob('*.spef.'+b+'.csv')):
        rows=list(csv.DictReader(p.open(encoding='utf-8')))
        allrows.extend(rows)
        print(p.name,len(rows),sum(int(r['n'])-int(r['remaining']) for r in rows))
    print(b,len(allrows), 'nets reduced',sum(r['n']!=r['remaining'] for r in allrows),'max loss',max(float(r['max_loss']) for r in allrows))
    for key in ('n','remaining','base_ms','neon_ms','opus_ms','neon_acc','neon_rej','neon_fb','opus_fb','cyc'):
        print(key, round(sum(float(r[key]) for r in allrows),4),end=' ')
    print()
