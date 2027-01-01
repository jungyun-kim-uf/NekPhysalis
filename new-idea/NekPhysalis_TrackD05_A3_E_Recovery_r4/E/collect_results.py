#!/usr/bin/env python3
"""Collect small audit/postprocess outputs by default; endpoint fields only on demand."""
import argparse,json,tarfile,hashlib,time
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--endpoint',help='exact case folder name, one at a time');p.add_argument('--group',help='case name prefix, e.g. h025_P6');a=p.parse_args()
root=Path(__file__).resolve().parent;rows=json.loads((root/'PREPARED.json').read_text())['cases'];stamp=time.strftime('%Y%m%d_%H%M%S')
fs=[root/'cases.csv',root/'PREPARED.json']; matched=0
for r in rows:
    c=root/r['case']
    if a.endpoint and c.name!=a.endpoint:continue
    if a.group and not c.name.startswith(a.group):continue
    matched+=1
    if a.endpoint:
        m=json.loads((c/'RUN_COMPLETE.json').read_text())
        fs.extend([c/m['fields'][0]['file'],c/m['fields'][-1]['file']]+[c/x['file'] for x in m['adjacent_fields']])
        assert all(f.exists() for f in fs)
    for pat in ('CASE_META.json','RUN_*','CORED_SUBMITTED_JOBID','*.err','*.dat','native_divergence.csv','native_momentum.csv','build.log','zp_run_metadata.txt'):
        fs.extend(c.glob(pat))
    for f in c.glob('slurm_*.log'):
        dest=c/(f.name+'.tail.txt')
        with f.open('rb') as src:
            src.seek(max(0,f.stat().st_size-256*1024));dest.write_bytes(src.read())
        fs.append(dest)
if not matched:raise SystemExit('No matching case')
post=root/'00Post_hP'
if not a.endpoint and post.exists():fs.extend(post.glob('*.csv'));fs.extend(post.glob('*.png'))
name='TDE_'+(a.endpoint or a.group or 'summary')+'_'+stamp+'.tar.gz'
with tarfile.open(root/name,'x:gz',compresslevel=3) as t:
    for f in sorted(set(fs)):
        if f.is_file():t.add(f,arcname=str(Path(root.name)/f.relative_to(root)))
h=hashlib.sha256()
with (root/name).open('rb') as f:
    for b in iter(lambda:f.read(1<<20),b''):h.update(b)
(root/(name+'.sha256')).write_text(h.hexdigest()+'  '+name+'\n')
print(name,(root/name).stat().st_size,'bytes')
