#!/usr/bin/env python3
import csv,json,re,shutil
from pathlib import Path
import numpy as np
from prepare import CASES
root=Path('probes');out=Path('collected');out.mkdir(exist_ok=False);rows=[];statuses=[]
for P,k,dt,steps in CASES:
 name=f'P{P:02d}_{k}';c=root/name;d=out/name;d.mkdir();rep=c/'probe_metrics/report.json'
 if c.exists():
  for pat in ['CASE_META.json','SIZE','STAGE12','set.par','set.usr','set.box','executed.sha256','*exit_code.txt','build.log','postprocess.log','feedback_audit.json','feedback_audit.log','slurm_*.log','slurm_*.err','stage*.dat','drag.dat','*selftest.dat','validation_input_audit.dat','zp_run_metadata.txt']:
   for f in c.glob(pat):
    if f.is_file() and not f.name.startswith(('stage37_samples_','stage38_rings_','stage39_samples_')):shutil.copy2(f,d/f.name)
  if (c/'probe_metrics').is_dir():shutil.copytree(c/'probe_metrics',d/'probe_metrics')
  if rep.exists():
   r=json.loads(rep.read_text());rows.extend(dict(case=name,**v) for v in r['fields'])
  else:r={}
  logs='\n'.join(p.read_text(errors='replace') for p in c.glob('slurm_*.log'));match=re.findall(r'Step\s+(\d+),\s*t=\s*([\d.Ee+-]+),\s*DT=\s*([\d.Ee+-]+),\s*C=\s*([\d.Ee+-]+)',logs);cfl=[float(x[3]) for x in match];statuses.append(dict(case=name,last_logged_step=int(match[-1][0]) if match else None,final_step_present=r.get('final_step_present',False),max_logged_CFL=max(cfl) if cfl else None,solver_exit=(c/'solver_exit_code.txt').read_text().strip() if (c/'solver_exit_code.txt').is_file() else None,post_exit=(c/'postprocess_exit_code.txt').read_text().strip() if (c/'postprocess_exit_code.txt').is_file() else None))
 else:statuses.append(dict(case=name,missing=True))
for st in statuses:
 c=root/st['case']; a=c/'feedback_audit.json'
 b=c/'build_exit_code.txt'
 st['build_exit']=b.read_text().strip() if b.is_file() else None
 st['feedback']=json.loads(a.read_text()) if a.is_file() else {'pass_live_feedback':False,'error':'missing audit'}
 st['valid_complete_trajectory']=bool(st.get('final_step_present') and st.get('solver_exit')=='0' and st.get('post_exit')=='0' and st['feedback'].get('pass_live_feedback'))
(out/'summary.json').write_text(json.dumps(dict(status=statuses,fields=rows,scope='actual short trajectories; not BF comparisons; failed snapshots not accepted'),indent=2));
if rows:
 with (out/'fields.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for f in ['INPUT_SHA256SUMS.txt','core_source.txt','core_patch.diff']:
 if (root/f).exists():shutil.copy2(root/f,out/f)
for f in ['jobs.txt','input_verification.log']:
 if Path(f).exists():shutil.copy2(f,out/f)
print(json.dumps(statuses,indent=2))
