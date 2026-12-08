import csv,json
from pathlib import Path
import pandas as pd
r=Path('results');rows=[];vol=[];missing=[]
for p in (3,5,6,8,10,12):
    d=r/f'P{p:02d}'; j=d/'report.json'
    if not j.is_file():missing.append(p);continue
    q=json.loads(j.read_text());
    for s in q['surface']:
        rows.append({'P':p,'time':q['time'],**s})
    v=pd.read_csv(d/'volume.csv');v.insert(0,'P',p);vol.append(v)
if rows:pd.DataFrame(rows).to_csv(r/'surface_summary.csv',index=False)
if vol:pd.concat(vol,ignore_index=True).to_csv(r/'volume_summary.csv',index=False)
(r/'collection_status.json').write_text(json.dumps({'missing_orders':missing,'complete':not missing,'note':'missing jobs are not passes; audit is not CFD validation'},indent=2))
print('Missing orders:',missing)
