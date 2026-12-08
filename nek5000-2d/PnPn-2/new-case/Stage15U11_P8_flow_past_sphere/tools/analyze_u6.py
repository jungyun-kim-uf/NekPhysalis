#!/usr/bin/env python3
"""128-step U6 comparison. Retain actual U5 32-step overlap, unchanged FAST gates."""
import csv,json,math,statistics,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from select_candidate import load_run,compare_metrics,compare_payload,PHYS,ABS
from analyze_u5 import profile,need,finite
MODES=['reference','reuse','history','affine']

def profile6(d,start,end,mode):
 tags=[];rows={}
 for line in (d/'trajectory.log').read_text().splitlines():
  q=line.split()
  if not q:continue
  if q[0]=='U6_MODE':tags.append(q[1:])
  if q[0]=='U6_PROFILE':
   k=int(q[1]);c=list(map(int,q[2:6]));v=list(map(float,q[6:]));need(k not in rows and len(c)==4 and len(v)==2 and finite(v),'bad U6 profile')
   a,b,o,actions=c;need(0<=b<=a<=1 and 0<=v[1]<=1.0000001,'bad U6 prediction gate')
   need((b==0 and o==0) or (b==1 and ((2<=o<=5) or (mode=='affine' and 11<=o<=14)) and v[1]<.95000001),'U6 prediction acceptance mismatch')
   if mode=='reference':need(c==[0,0,0,0],'reference changed')
   else:need(1<=actions<=2,'unexpected base guess action count')
   if mode in ('reference','reuse'):need(a==0,'history disabled')
   else:need(a==int(k>=start+3),'missing accepted consecutive history')
   rows[k]=c+v
 need(tags==[[mode]] and set(rows)==set(range(start+1,end+1)),'U6 mode/window mismatch')
 with (d/'u6_profile.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['step','history_attempt','history_accept','order_or_rank','base_guess_actions','guess_s','history_residual_ratio']);w.writerows([k,*rows[k]] for k in sorted(rows))
 return {'history_attempts':sum(x[0] for x in rows.values()),'history_accepts':sum(x[1] for x in rows.values()),'mean_base_guess_actions':statistics.mean(x[3] for x in rows.values()),'mean_guess_s':statistics.mean(x[4] for x in rows.values())}

def main(out):
 start,end=map(int,(out/'window.txt').read_text().split());need((start,end)==(1000,1128),'wrong U6 window')
 with (ROOT/'tools/u5_project_history.csv').open() as f:old={int(x['step']):x for x in csv.DictReader(f)}
 need(set(old)==set(range(1001,1033)),'historical overlap incomplete')
 report={'start':start,'end':end,'ranks':32,'reference_job':54518620,'historical_overlap':[1001,1032],'native_time_advance':False,'production':False,'modes':{},'best_regression_candidate':None,'target_s_per_step':.18,'near_target_s_per_step':.36};base=None
 for mode in MODES:
  d=out/mode
  try:
   need((d/'RUN_OK').exists(),'run/checkpoint/field gate failed')
   need(json.loads((d/'field_export_report.json').read_text())['status']=='PASS','field gate')
   r=load_run(d,start,end);row={k:v for k,v in r.items() if k not in ('metrics','steps','cfl')};row.update(profile(d,start,end,r,'project'));row.update(profile6(d,start,end,mode))
   with (d/'performance_history.csv').open() as f:hist=list(csv.DictReader(f))
   tail=hist[len(hist)//3:];row['full_mean_step_s']=statistics.mean(float(z['step_s']) for z in hist);row['full_sum_step_s']=sum(float(z['step_s']) for z in hist);row['tail_mean_profile']={k:statistics.mean(float(z[k]) for z in tail) for k in hist[0] if k.endswith('_s') or k.endswith('_calls')}
   err=[max(abs(r['metrics'][k][j]-float(old[k][key])) for k in old) for j,key in enumerate(PHYS)]
   need(all(e<=tol for e,tol in zip(err,ABS)),'U5 historical metric regression');row['historical_max_abs_difference']=dict(zip(PHYS,err))
   if mode=='reference':base=r;row['regression']='reference'
   else:
    need(base is not None,'missing valid reference');row['monitor_max_abs_difference']=compare_metrics(base,r);row['checkpoint_regression']=compare_payload(out/'reference',d,end);row['regression']='PASS';row['speedup']=base['mean_step_s']/r['mean_step_s'];row['median_speedup']=base['median_step_s']/r['median_step_s'];row['full_speedup']=report['modes']['reference']['full_mean_step_s']/row['full_mean_step_s']
   row['conditional_40000_hours']=(40000*r['mean_step_s']+row['u3_inverse_setup_s']+sum(row['setup_seconds'].values()))/3600;row['ratio_to_reported_U20']=r['mean_step_s']/.18;row['near_U20_target_0p36']=r['mean_step_s']<=.36
   report['modes'][mode]=row
  except Exception as e:report['modes'][mode]={'regression':'FAIL','reason':str(e)}
 good=[m for m in MODES[1:] if report['modes'][m].get('regression')=='PASS' and report['modes'][m]['speedup']>=1.10 and report['modes'][m]['full_speedup']>=1.10]
 if good:report['best_regression_candidate']=min(good,key=lambda m:report['modes'][m]['full_mean_step_s'])
 (out/'u6_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
 return 0 if base is not None else 1
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
