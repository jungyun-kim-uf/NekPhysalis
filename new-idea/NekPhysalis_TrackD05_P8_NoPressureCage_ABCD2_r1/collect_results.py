#!/usr/bin/env python3
"""Small diagnostics first. Optional individual endpoint archives, not all histories."""
import argparse,tarfile,hashlib,time
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--endpoint',choices=['A2','B2','C2','D2','all']);p.add_argument('--smoke',action='store_true');a=p.parse_args()
root=Path(__file__).resolve().parent; stamp=time.strftime('%Y%m%d_%H%M%S')
def pack(name,files):
    out=root/name
    with tarfile.open(out,'x:gz',compresslevel=3) as t:
        for f in sorted(set(files)):
            if f.is_file():t.add(f,arcname=str(Path(root.name)/f.relative_to(root)))
    h=hashlib.sha256()
    with out.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    out.with_name(out.name+'.sha256').write_text(h.hexdigest()+'  '+out.name+'\n')
    print(out.name, out.stat().st_size)
if a.endpoint:
    import json
    for c in (['A2','B2','C2','D2'] if a.endpoint=='all' else [a.endpoint]):
        d=root/c;m=json.loads((d/'RUN_COMPLETE.json').read_text())
        fs=[d/m['fields'][0]['file'],d/m['fields'][-1]['file']]+[d/x['file'] for x in m['adjacent_fields']]
        assert all(f.is_file() for f in fs)
        pack(f'TD05_Poff_{c}_endpoint_{stamp}.tar.gz',fs+[d/'CASE_META.json',d/'RUN_COMPLETE.json'])
else:
    files=[root/'PREPARED.json',root/'cases.csv']
    for c in ('A2','B2','C2','D2'):
        d=root/('SMOKE_'+c if a.smoke else c)
        for pat in ('CASE_META.json','RUN_*','CORED_SUBMITTED_JOBID','*.dat','*.err','build.log','zp_run_metadata.txt'):
            files+=list(d.glob(pat))
        # Preserve useful ends of potentially massive per-step log without packaging entire log.
        for f in d.glob('slurm_*.log'):
            q=d/(f.name+'.tail.txt')
            with f.open('rb') as fin:
                fin.seek(max(0,f.stat().st_size-512*1024));q.write_bytes(fin.read())
            files.append(q)
    if not a.smoke and (root/'00Post_CoreD').exists():files+=list((root/'00Post_CoreD').rglob('*.csv'))
    pack(f'TD05_Poff_{"smoke" if a.smoke else "results"}_{stamp}.tar.gz',files)
