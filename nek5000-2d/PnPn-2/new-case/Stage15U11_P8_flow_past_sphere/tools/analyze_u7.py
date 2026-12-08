#!/usr/bin/env python3
"""Compare 128-step U7 candidates; unchanged original physics and U6 history gates."""
import csv,json,math,statistics,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from select_candidate import load_run,compare_metrics,compare_payload,PHYS,ABS
from analyze_u5 import profile,need,finite
from analyze_u6 import profile6
MODES=['reference','xxt','patchcache','combined']

def profile7(d,start,end,r,mode):
 xxt=mode in ('xxt','combined');patch=mode in ('patchcache','combined')
 tags=[];rows={};audits={k:{} for k in ('U7_COARSE_ASSEMBLY','U7_XXT_AUDIT','U7_PRESSURE_PRE_AUDIT','U7_PATCH_AUDIT')};setup={};top=[]
 for line in (d/'trajectory.log').read_text().splitlines():
  q=line.split()
  if not q:continue
  k=q[0]
  if k=='U7_MODE':tags.append(q[1:])
  elif k in audits:
   probe=int(q[1]);v=list(map(float,q[2:]));need(probe not in audits[k] and len(v)==2 and finite(v),'bad '+k)
   if k=='U7_COARSE_ASSEMBLY':need(v[0]<=1e-9 and v[1]>0,'coarse assembly mismatch')
   elif k=='U7_PATCH_AUDIT':need(v[0]<=1e-6 and v[1]<=1,'fused patch mismatch')
   else:need(max(v)<=1e-9,'XXT mismatch')
   audits[k][probe]=v
  elif k in ('U7_XXT_SETUP_SECONDS','U7_PATCH_SETUP_SECONDS'):
   v=float(q[1]);need(k not in setup and finite([v]),'invalid setup record');setup[k]=v
  elif k=='U7_COARSE_TOPOLOGY':
   n,nc=map(int,q[1:3]);v=list(map(float,q[3:]));need(n>0 and nc>0 and len(v)==2 and finite(v) and max(v)<=1e-12,'bad topology');top.append([n,nc,*v])
  elif k=='U7_PROFILE':
   step=int(q[1]);c=list(map(int,q[2:4]));s=float(q[4]);it=r['steps'][step][0]
   need(step not in rows and c==[it*int(xxt),it*int(patch)] and finite([s]) and (xxt or s==0),'U7 actual path/counter mismatch')
   rows[step]=c+[s]
 need(tags==[[mode,'T' if xxt else 'F','T' if patch else 'F']],'U7 mode tag')
 need(set(rows)==set(range(start+1,end+1)),'missing U7 accepted profile')
 for k,v in audits.items():need(set(v)==({1,2,3} if (patch if k=='U7_PATCH_AUDIT' else xxt) else set()),'missing/unexpected '+k)
 need(len(top)==int(xxt) and set(setup)==({'U7_XXT_SETUP_SECONDS'} if xxt else set())|({'U7_PATCH_SETUP_SECONDS'} if patch else set()),'setup contract')
 with (d/'u7_profile.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['step','xxt_calls','fused_patch_calls','xxt_s']);w.writerows([k,*v] for k,v in sorted(rows.items()))
 tail=sorted(rows)[len(rows)//3:]
 return {'u7_startup_audits':audits,'u7_setup_seconds':setup,'u7_coarse_topology':top,'u7_tail_xxt_s':statistics.mean(rows[k][2] for k in tail),'u7_tail_xxt_calls':statistics.mean(rows[k][0] for k in tail),'u7_tail_fused_patch_calls':statistics.mean(rows[k][1] for k in tail)}

def main(out):
 start,end=map(int,(out/'window.txt').read_text().split());need((start,end)==(1000,1128),'wrong U7 window')
 with (ROOT/'tools/u6_history_reference.csv').open() as f:old={int(x['step']):x for x in csv.DictReader(f)}
 need(set(old)==set(range(start+1,end+1)),'U6 historical trajectory missing')
 report={'start':start,'end':end,'ranks':32,'reference_job':54519720,'historical_overlap':[1001,1128],'native_time_advance':False,'production':False,'modes':{},'best_regression_candidate':None,'target_s_per_step':.18,'near_target_s_per_step':.36};base=None
 for mode in MODES:
  d=out/mode
  try:
   need((d/'RUN_OK').exists(),'run/checkpoint/field gate failed; inspect startup/trajectory')
   need(json.loads((d/'field_export_report.json').read_text())['status']=='PASS','field gate')
   r=load_run(d,start,end);row={k:v for k,v in r.items() if k not in ('metrics','steps','cfl')};row.update(profile(d,start,end,r,'project'));row.update(profile6(d,start,end,'history'));row.update(profile7(d,start,end,r,mode))
   with (d/'performance_history.csv').open() as f:hist=list(csv.DictReader(f))
   tail=hist[len(hist)//3:];row['full_mean_step_s']=statistics.mean(float(z['step_s']) for z in hist);row['full_sum_step_s']=sum(float(z['step_s']) for z in hist);row['tail_mean_profile']={k:statistics.mean(float(z[k]) for z in tail) for k in hist[0] if k.endswith('_s') or k.endswith('_calls')}
   err=[max(abs(r['metrics'][k][j]-float(old[k][key])) for k in old) for j,key in enumerate(PHYS)]
   need(all(e<=tol for e,tol in zip(err,ABS)),'U6 historical metric regression');row['historical_max_abs_difference']=dict(zip(PHYS,err))
   if mode=='reference':base=r;row['regression']='reference'
   else:
    need(base is not None,'missing valid reference');row['monitor_max_abs_difference']=compare_metrics(base,r);row['checkpoint_regression']=compare_payload(out/'reference',d,end);row['regression']='PASS';row['speedup']=base['mean_step_s']/r['mean_step_s'];row['median_speedup']=base['median_step_s']/r['median_step_s'];row['full_speedup']=report['modes']['reference']['full_mean_step_s']/row['full_mean_step_s']
   row['conditional_40000_hours']=(40000*r['mean_step_s']+row['u3_inverse_setup_s']+sum(row['setup_seconds'].values())+sum(row['u7_setup_seconds'].values()))/3600;row['ratio_to_reported_U20']=r['mean_step_s']/.18;row['near_U20_target_0p36']=r['mean_step_s']<=.36
   report['modes'][mode]=row
  except Exception as e:report['modes'][mode]={'regression':'FAIL','reason':str(e)}
 good=[m for m in MODES[1:] if report['modes'][m].get('regression')=='PASS' and report['modes'][m]['speedup']>=1.10 and report['modes'][m]['full_speedup']>=1.10]
 if good:report['best_regression_candidate']=min(good,key=lambda m:report['modes'][m]['full_mean_step_s'])
 (out/'u7_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
 return 0 if base is not None else 1
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
