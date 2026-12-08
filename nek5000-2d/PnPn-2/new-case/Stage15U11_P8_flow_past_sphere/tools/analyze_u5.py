#!/usr/bin/env python3
"""Fixed same-restart U5 benchmark, unchanged U3/U4/FAST regression gates."""
import csv,json,math,statistics,sys,re
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from select_candidate import load_run,compare_metrics,compare_payload,PHYS,ABS
MODES=['reference','long','project','cheap_upper','hybrid']
FLAGS={'reference':(20,False,False),'long':(40,False,False),'project':(40,True,False),'cheap_upper':(20,False,True),'hybrid':(40,True,True)}

def need(ok,msg):
 if not ok:raise ValueError(msg)
def finite(v):return all(math.isfinite(x) and x>=0 for x in v)
def profile(d,start,end,r,mode):
 rows={};audits={};u3={};invs={};u3audit={};setup=[];u3setup=[];tags=[];pol=[];u3tags=[]
 restart,reuse,upper=FLAGS[mode]
 bank=cache=True
 u5={};u5tags=[]
 for line in (d/'trajectory.log').read_text().splitlines():
  q=line.split()
  if not q:continue
  key=q[0]
  if key=='U4_PROFILE':
   k=int(q[1]);v=list(map(float,q[2:7]));c=list(map(int,q[7:]));it=r['steps'][k][0];mult=2 if upper else 1
   need(k not in rows and len(v)==5 and finite(v) and len(c)==5 and all(x>=0 for x in c),'invalid U4 profile')
   need((c[0]>0)==bank and c[1]==(2*mult*it if bank else 0) and c[2]==it and c[3]==it and c[4]==(it if upper else 0),'U4 mode/counter mismatch')
   rows[k]=v+c
  elif key=='U5_MODE':u5tags.append(q[1:])
  elif key=='U5_PROFILE':
   k=int(q[1]);c=list(map(int,q[2:6]));v=list(map(float,q[6:]));need(k not in u5 and len(c)==4 and len(v)==2 and finite(v) and 0<=c[1]<=c[0]<=1 and 0<=c[2]<=restart and c[3]>=0 and v[1]<=1,'U5 profile')
   need((reuse or c[:3]==[0,0,0]) and (c[1]==0 or v[1]<.95+1e-8),'U5 projection contract');u5[k]=c+v
  elif key=='U4_STARTUP_AUDIT':
   k=int(q[1]);v=list(map(float,q[2:]));need(k not in audits and len(v)==7 and finite(v) and max(v[:3])<=5e-12 and max(v[3:5])<=1e-9 and v[5]<=1e-13 and v[6]<=5e-12,'U4 startup gate');audits[k]=v
  elif key=='U4_SETUP_SECONDS':setup.append(list(map(float,q[1:])))
  elif key=='U4_COARSE_POLICY':pol.append([int(q[1]),*map(float,q[2:])])
  elif key=='U4_MODE':tags.append(q[1:])
  elif key=='U3_MODE':u3tags.append(q[1:])
  elif key=='U3_INVERSE_SETUP_SECONDS':u3setup.append(float(q[1]))
  elif key=='U3_STARTUP_AUDIT':
   k=int(q[1]);v=list(map(float,q[2:]));need(k not in u3audit and len(v)==4 and finite(v) and v[0]<=1e-6 and v[1]<=1 and max(v[2:])<=5e-12,'U3 startup gate');u3audit[k]=v
  elif key=='U3_PROFILE':
   k=int(q[1]);v=list(map(float,q[2:5]));c=list(map(int,q[5:]));need(k not in u3 and len(v)==3 and finite(v) and v[2]==0 and len(c)==2 and c[0]==r['steps'][k][0] and c[1]>=c[0],'U3 cached profile');u3[k]=v+c
  elif key=='U2_INVERSES':
   k=int(q[1]);v=list(map(int,q[2:]));need(k not in invs and v==[i*r['steps'][k][0] for i in ((0,2,1,5) if upper else (0,1,1,2))],'U2 inverse count');invs[k]=v
 expected=set(range(start+1,end+1))
 need(set(rows)==set(u3)==set(invs)==set(u5)==expected and set(audits)==set(u3audit)=={1,2,3},'missing U4/U3 records')
 need(len(tags)==1 and len(tags[0])==5 and tags[0][:4]==['combined','T','T','F'] and int(tags[0][4])>0,'U4 mode tag')
 need(u3tags==[['cached','2','F']],'not U3 cached reference')
 need(u5tags==[[mode,str(restart),'T' if reuse else 'F','T' if upper else 'F','1']],'U5 mode tag')
 need(len(setup)==1 and len(setup[0])==2 and finite(setup[0]) and len(u3setup)==1 and finite(u3setup),'setup records')
 need(len(pol)==int(cache),'coarse policy count')
 if cache:
  v=pol[0];need(len(v)==7 and v[0]==1 and finite(v[1:]) and v[4+v[0]]<=1e-9,'invalid chosen coarse action')
 tail=sorted(rows)[len(rows)//3:]
 names=['bank_s','outer_local_s','outer_gs_s','bank_cross_s','upper_correction_s','bank_calls','bank_cross_calls','fused_schwarz_calls','coarse_policy_calls','upper_calls']
 with (d/'u4_profile.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['step',*names]);w.writerows([k,*rows[k]] for k in sorted(rows))
 with (d/'u5_profile.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['step','attempts','accepted','basis_columns','cycles','projection_s','residual_ratio']);w.writerows([k,*u5[k]] for k in sorted(u5))
 return {'u5_projection_attempts':sum(x[0] for x in u5.values()),'u5_projection_accepted':sum(x[1] for x in u5.values()),'u5_mean_cycles':statistics.mean(x[3] for x in u5.values()),'u5_mean_projection_s':statistics.mean(x[4] for x in u5.values()),'startup_audit':audits,'u3_startup_audit':u3audit,'coarse_dimension':int(tags[0][4]),'coarse_policy':pol[0] if pol else None,'setup_seconds':dict(zip(['bank','coarse'],setup[0])),'u3_inverse_setup_s':u3setup[0], 'tail_u4':dict(zip(names,[statistics.mean(rows[k][j] for k in tail) for j in range(len(names))])), 'tail_u3':dict(zip(['patch_preconditioner_s','J_and_port_reduce_s','augmentation_s','patch_applications','coupled_actions'],[statistics.mean(u3[k][j] for k in tail) for j in range(5)]))}

def main(out):
 start,end=map(int,(out/'window.txt').read_text().split());need((start,end)==(1000,1032),'wrong matched window')
 with (ROOT/'tools/u4_combined_history.csv').open() as f:old={int(x['step']):x for x in csv.DictReader(f)}
 report={'start':start,'end':end,'ranks':32,'reference_job':54517461,'native_time_advance':False,'production':False,'modes':{},'best_regression_candidate':None,'target_s_per_step':.18,'near_target_s_per_step':.36};base=None
 for mode in MODES:
  d=out/mode
  try:
   need((d/'RUN_OK').exists(),'run/checkpoint/field gate failed')
   need(json.loads((d/'field_export_report.json').read_text())['status']=='PASS','field gate')
   r=load_run(d,start,end);row={k:v for k,v in r.items() if k not in ('metrics','steps','cfl')};row.update(profile(d,start,end,r,mode))
   with (d/'performance_history.csv').open() as f:hist=list(csv.DictReader(f))
   tail=hist[len(hist)//3:];row['full_mean_step_s']=statistics.mean(float(z['step_s']) for z in hist);row['full_sum_step_s']=sum(float(z['step_s']) for z in hist);row['tail_mean_profile']={k:statistics.mean(float(z[k]) for z in tail) for k in hist[0] if k.endswith('_s') or k.endswith('_calls')}
   err=[max(abs(r['metrics'][k][j]-float(old[k][key])) for k in r['metrics']) for j,key in enumerate(PHYS)]
   need(all(e<=tol for e,tol in zip(err,ABS)),'U4 historical metric regression');row['historical_max_abs_difference']=dict(zip(PHYS,err))
   if mode=='reference':base=r;row['regression']='reference'
   else:
    need(base is not None,'missing valid reference')
    row['monitor_max_abs_difference']=compare_metrics(base,r);row['checkpoint_regression']=compare_payload(out/'reference',d,end)
    row['regression']='PASS';row['speedup']=base['mean_step_s']/r['mean_step_s'];row['median_speedup']=base['median_step_s']/r['median_step_s']
   row['conditional_40000_hours']=(40000*r['mean_step_s']+row['u3_inverse_setup_s']+sum(row['setup_seconds'].values()))/3600
   row['ratio_to_reported_U20']=r['mean_step_s']/.18;row['near_U20_target_0p36']=r['mean_step_s']<=.36
   if mode!='reference':row['full_speedup']=report['modes']['reference']['full_mean_step_s']/row['full_mean_step_s']
   report['modes'][mode]=row
  except Exception as e:report['modes'][mode]={'regression':'FAIL','reason':str(e)}
 good=[m for m in MODES[1:] if report['modes'][m].get('regression')=='PASS' and report['modes'][m]['speedup']>=1.10 and report['modes'][m]['full_speedup']>=1.10]
 if good:report['best_regression_candidate']=min(good,key=lambda m:report['modes'][m]['full_mean_step_s'])
 (out/'u5_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
 return 0 if base is not None else 1
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
