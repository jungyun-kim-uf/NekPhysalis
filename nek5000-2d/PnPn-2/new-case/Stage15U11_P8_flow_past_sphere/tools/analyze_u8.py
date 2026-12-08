#!/usr/bin/env python3
"""Compare U8 candidates against actual U7 XXT, with unchanged acceptance gates."""
import csv,json,math,statistics,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from select_candidate import load_run,compare_metrics,compare_payload,PHYS,ABS
from analyze_u5 import profile,need,finite
from analyze_u6 import profile6
MODES=['reference','trace','reaction','compact']

from analyze_u7 import profile7

def profile8(d,start,end,mode):
 tr=mode in ('trace','compact');rx=mode in ('reaction','compact')
 tags=[];audits={};rows={};layout=[]
 for line in (d/'trajectory.log').read_text().splitlines():
  q=line.split()
  if not q:continue
  if q[0]=='U8_MODE':tags.append(q[1:])
  elif q[0]=='U8_PORT_LAYOUT':
   n,m,total,active=map(int,q[1:]);need(0<m<=n and 1<=active<=32 and m<=total<=m*active,'invalid compact port layout');layout.append([n,m,total,active])
  elif q[0]=='U8_PORT_AUDIT':
   k=int(q[1]);v=list(map(float,q[2:]));need(k not in audits and len(v)==4 and finite(v) and max(v)<=5e-12,'U8 audit');audits[k]=v
  elif q[0]=='U8_PROFILE':
   k=int(q[1]);a,b=map(int,q[2:4]);v=list(map(float,q[4:]));need(k not in rows and (a>0 if tr else a==0) and (b>0 if rx else b==0) and len(v)==2 and finite(v),'U8 path counters');rows[k]=[a,b,*v]
 need(tags==[[mode,'T' if tr else 'F','T' if rx else 'F']],'U8 mode tag')
 need(set(rows)==set(range(start+1,end+1)),'missing U8 profiles')
 need(set(audits)==({1,2,3} if tr or rx else set()) and len(layout)==int(tr or rx),'missing U8 setup')
 with (d/'u8_profile.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['step','trace_calls','reaction_calls','trace_s','reaction_local_s']);w.writerows([k,*v] for k,v in sorted(rows.items()))
 tail=sorted(rows)[len(rows)//3:]
 return {'u8_audits':audits,'u8_layout':layout,'u8_tail_profile':[statistics.mean(rows[k][i] for k in tail) for i in range(4)]}

def main(out):
 start,end=map(int,(out/'window.txt').read_text().split());need((start,end)==(1000,1128),'wrong U8 window')
 with (ROOT/'tools/u7_xxt_reference.csv').open() as f:old={int(x['step']):x for x in csv.DictReader(f)}
 need(set(old)==set(range(start+1,end+1)),'U7 historical trajectory missing')
 report={'start':start,'end':end,'ranks':32,'reference_job':54521379,'historical_overlap':[1001,1128],'native_time_advance':False,'production':False,'modes':{},'best_regression_candidate':None,'target_s_per_step':.18,'near_target_s_per_step':.36};base=None
 for mode in MODES:
  d=out/mode
  try:
   need((d/'RUN_OK').exists(),'run/checkpoint/field gate failed; inspect startup/trajectory')
   need(json.loads((d/'field_export_report.json').read_text())['status']=='PASS','field gate')
   r=load_run(d,start,end);row={k:v for k,v in r.items() if k not in ('metrics','steps','cfl')};row.update(profile(d,start,end,r,'project'));row.update(profile6(d,start,end,'history'));row.update(profile7(d,start,end,r,'xxt'));row.update(profile8(d,start,end,mode))
   with (d/'performance_history.csv').open() as f:hist=list(csv.DictReader(f))
   tail=hist[len(hist)//3:];row['full_mean_step_s']=statistics.mean(float(z['step_s']) for z in hist);row['full_sum_step_s']=sum(float(z['step_s']) for z in hist);row['tail_mean_profile']={k:statistics.mean(float(z[k]) for z in tail) for k in hist[0] if k.endswith('_s') or k.endswith('_calls')}
   err=[max(abs(r['metrics'][k][j]-float(old[k][key])) for k in old) for j,key in enumerate(PHYS)]
   need(all(e<=tol for e,tol in zip(err,ABS)),'U7 historical metric regression');row['historical_max_abs_difference']=dict(zip(PHYS,err))
   if mode=='reference':base=r;row['regression']='reference'
   else:
    need(base is not None,'missing valid reference');row['monitor_max_abs_difference']=compare_metrics(base,r);row['checkpoint_regression']=compare_payload(out/'reference',d,end);row['regression']='PASS';row['speedup']=base['mean_step_s']/r['mean_step_s'];row['median_speedup']=base['median_step_s']/r['median_step_s'];row['full_speedup']=report['modes']['reference']['full_mean_step_s']/row['full_mean_step_s']
   row['conditional_40000_hours']=(40000*r['mean_step_s']+row['u3_inverse_setup_s']+sum(row['setup_seconds'].values())+sum(row['u7_setup_seconds'].values()))/3600;row['ratio_to_reported_U20']=r['mean_step_s']/.18;row['near_U20_target_0p36']=r['mean_step_s']<=.36
   report['modes'][mode]=row
  except Exception as e:report['modes'][mode]={'regression':'FAIL','reason':str(e)}
 good=[m for m in MODES[1:] if report['modes'][m].get('regression')=='PASS' and report['modes'][m]['speedup']>=1.10 and report['modes'][m]['full_speedup']>=1.10]
 if good:report['best_regression_candidate']=min(good,key=lambda m:report['modes'][m]['full_mean_step_s'])
 (out/'u8_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
 return 0 if base is not None else 1
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
