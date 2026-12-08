#!/usr/bin/env python3
import csv,json,statistics,sys,math
from pathlib import Path
from select_candidate import load_run,compare_payload,compare_metrics,PHYS,ABS
MODES=['reference','kernels','cycle','local','local_predict']
def main(out):
 start,end=map(int,(out/'window.txt').read_text().split());report={'start':start,'end':end,'ranks':32,'production':False,'modes':{},'best_regression_candidate':None};base=None
 for mode in MODES:
  d=out/mode
  try:
   if not (d/'RUN_OK').exists():raise ValueError('run/checkpoint gate failed')
   r=load_run(d,start,end)
   row={k:v for k,v in r.items() if k not in ('metrics','steps','cfl')}
   rec={}
   for line in (d/'trajectory.log').read_text().splitlines():
    q=line.split()
    if q and q[0]=='U2_INVERSES':
     k=int(q[1]);v=list(map(int,q[2:]));
     if k in rec or len(v)!=4 or min(v)<0:raise ValueError('invalid inverse counts')
     rec[k]=v
   if set(rec)!=set(range(start+1,end+1)):raise ValueError('missing inverse counters')
   expect={'reference':(4,0,0,0),'kernels':(4,0,0,0),'cycle':(0,1,2,1),'local':(0,1,1,2),'local_predict':(0,1,1,2)}[mode]
   for k,v in rec.items():
    if v!=[x*r['steps'][k][0] for x in expect]:raise ValueError('inverse mode/call count mismatch')
   row['inverse_counts']=[sum(v[i] for v in rec.values()) for i in range(4)]
   text=(d/'trajectory.log').read_text().splitlines()
   audits=[line.split()[2:] for line in text if line.strip().startswith('U2_KERNEL_AUDIT ')]
   if mode!='reference':
    if len(audits)!=2 or any(len(a)!=3 or any(not math.isfinite(float(x)) or abs(float(x))>5e-12 for x in a) for a in audits):raise ValueError('missing/failed startup kernel audit')
    row['kernel_audit']=[[float(x) for x in a] for a in audits]
    direct=[line.split()[-1] for line in text if line.strip().startswith('U2_PORT_DIRECT ')]
    if len(direct)!=1:raise ValueError('missing port path record')
    row['port_direct']=direct[0].upper()=='T'
   kt={}
   for line in text:
    q=line.split()
    if q and q[0]=='U2_KERNEL_TIMES':
     k=int(q[1]);v=[float(x) for x in q[2:]]
     if k in kt or len(v)!=2 or any(not math.isfinite(x) or x<0 for x in v):raise ValueError('bad kernel timing')
     kt[k]=v
   if set(kt)!=set(range(start+1,end+1)):raise ValueError('missing kernel timings')
   tailk=sorted(kt)[len(kt)//3:]
   row['tail_cross_s']=statistics.mean(kt[k][0] for k in tailk)
   row['tail_patch_reaction_s']=statistics.mean(kt[k][1] for k in tailk)
   with (d/'performance_history.csv').open() as f: rows=list(csv.DictReader(f))
   tail=rows[len(rows)//3:]
   row['tail_mean_profile']={k:statistics.mean(float(z[k]) for z in tail) for k in rows[0] if k.endswith('_s') or k.endswith('_calls')}
   if mode=='reference':base=r;row['regression']='reference'
   else:
    if base is None:raise ValueError('missing reference')
    row['monitor_max_abs_difference']=compare_metrics(base,r)
    row['checkpoint_regression']=compare_payload(out/'reference',d,end)
    row['regression']='PASS';row['speedup']=base['median_step_s']/r['median_step_s']
   row['conditional_40000_hours']=40000*r['median_step_s']/3600
   row['ratio_to_reported_U20']=r['median_step_s']/.18
   row['near_U20_target_0p36']=r['median_step_s']<=.36
   report['modes'][mode]=row
  except Exception as e:report['modes'][mode]={'regression':'FAIL','reason':str(e)}
 good=[m for m in MODES[1:] if report['modes'][m].get('regression')=='PASS' and report['modes'][m]['speedup']>=1.10]
 if good:report['best_regression_candidate']=min(good,key=lambda m:report['modes'][m]['median_step_s'])
 (out/'u2_report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));return 0 if base is not None else 1
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
