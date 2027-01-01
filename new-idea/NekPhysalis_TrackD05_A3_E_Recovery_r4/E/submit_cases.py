#!/usr/bin/env python3
"""Submit full runs directly; no smoke prerequisite. Existing submissions skipped."""
import argparse,json,subprocess,os
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('study',choices=['all','h','p','one'])
p.add_argument('selection',nargs='?')
p.add_argument('--dry-run',action='store_true')
p.add_argument('--variation',choices=['E'])
p.add_argument('--max-p',type=int,help='submit only P <= this degree')
p.add_argument('--skip-p6',action='store_true',help='skip P6 if already run in the other package')
a=p.parse_args()
root=Path(__file__).resolve().parent
rows=json.loads((root/'PREPARED.json').read_text())['cases']
def select(r):
    if a.max_p is not None and r['P']>a.max_p:return False
    if a.skip_p6 and r['P']==6:return False
    if a.variation and r['variation']!=a.variation:return False
    if a.study=='one':return r['case']==a.selection
    if a.study=='coarse':return r['study']=='coarse'
    if r['domain']!='small':return False
    if a.study=='all':return True
    if a.study=='h':return r['study'] in ('h','h+p') and (a.selection is None or r['group']==a.selection)
    if a.study=='p':return r['study'] in ('p','h+p') and (a.selection is None or 'P'+str(r['P'])==a.selection.upper())
chosen=[r for r in rows if select(r)]
if not chosen:raise SystemExit('No matching case. h groups: h100 h050 h025 h0125; p groups: P3 P6 P9 P12 P15.')
if not a.dry_run:subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS.txt'],cwd=root,check=True)
for r in chosen:
    d=root/r['case']; job=d/'CORED_SUBMITTED_JOBID'
    if any((d/f).exists() for f in ('RUN_STARTED','RUN_COMPLETE.json','CORED_SUBMITTED_JOBID')) or any(d.glob('set0.f*')):
        print('SKIP existing',d.name,flush=True);continue
    if a.dry_run:print(d.name,r['ranks'],r['walltime']);continue
    # Exclusive submission marker to prevent duplicate jobs from concurrent launchers.
    with job.open('x') as f:
        try:
            result=subprocess.run(['sbatch','--parsable','set.slurm'],cwd=d,check=True,capture_output=True,text=True)
            f.write(result.stdout.strip()+'\n'); f.flush();os.fsync(f.fileno())
        except subprocess.CalledProcessError as e:
            f.write('SUBMISSION_FAILED: '+e.stderr.strip()+'\n');raise
    print(d.name,result.stdout.strip(),flush=True)
