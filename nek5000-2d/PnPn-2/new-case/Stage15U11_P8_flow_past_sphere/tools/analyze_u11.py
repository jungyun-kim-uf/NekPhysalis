#!/usr/bin/env python3
"""End-time continuation audit, no new accuracy thresholds or production promotion."""
import csv,json,math,statistics,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT));sys.path.insert(0,str(ROOT/'tools'))
from select_candidate import load_run,PHYS,ABS
from analyze_u5 import profile,need
from analyze_u6 import profile6
from analyze_u7 import profile7
from analyze_u8 import profile8
from verify_fields import read_nek
from exterior_divergence import measure
from analyze_u9 import surface
START,END=4000,40000
MILESTONES=[10000,20000,30000,40000]
FIELDS=[START,*MILESTONES]

from check_restart_field import compare_restart
from trial_audit_u11 import validate_trial_records

def check_restart_records(lines,old):
    records=[];bdf=[];io={};complete=set()
    for ln in lines:
        q=ln.split()
        if not q:continue
        if q[0]=='EXACT_WALL_FORCE_CLOSURE' and int(q[1])==START:records.append(list(map(float,q[2:])))
        if q[0]=='CHECKPOINT_BDF_REPLAY':bdf.append((int(q[1]),*map(float,q[2:])))
        if q[0]=='PERF_FIELD_IO':
            k=int(q[1]);v=float(q[2]);need(k not in io and math.isfinite(v) and v>=0,'invalid field timing');io[k]=v
        if q[0]=='CHECKPOINT_WRITES_COMPLETED':
            k=int(q[1]);need(k not in complete,'duplicate checkpoint record');complete.add(k)
    need(len(records)==1 and len(records[0])==len(PHYS),'missing restart physical monitor')
    err=[abs(x-float(old[k])) for x,k in zip(records[0],PHYS)];need(all(math.isfinite(e) and e<=tol for e,tol in zip(err,ABS)),'restart physical regression')
    need(len(bdf)==1 and len(bdf[0])==3 and bdf[0][0]==START and 0<=bdf[0][1]<=1e-11 and 0<=bdf[0][2]<=1e-8,'restart BDF replay')
    need(set(io)==set(FIELDS),'missing field I/O profile')
    expected={k+j for k in range(START+1000,END+1,1000) for j in (-2,-1,0)}
    need(complete==expected,'missing or unexpected checkpoint writes')
    return dict(restart_monitor_max_abs_difference=dict(zip(PHYS,err)),restart_bdf_replay=bdf[0],field_io_seconds=io,checkpoint_steps=sorted(complete))

def summarize(rows,lo,hi):
    q=[v for v in rows if lo<=int(v['step'])<=hi];need(len(q)==hi-lo+1,'window missing')
    times=[float(v['step_s']) for v in q]
    need(all(math.isfinite(t) and t>0 for t in times),'invalid timing')
    last=q[-1];cd=float(last['cd_pressure'])+float(last['cd_viscous']);cl=float(last['cd_lamb_pressure'])+float(last['cd_lamb_viscous'])
    return dict(start=lo,end=hi,mean_step_s=statistics.mean(times),median_step_s=statistics.median(times),max_step_s=max(times),sum_step_s=sum(times),mean_iterations=statistics.mean(int(v['iterations']) for v in q),max_iterations=max(int(v['iterations']) for v in q),maxima={k:max(float(v[k]) for v in q) for k in ['normal_rms','slip_rms','max_penetration','max_slip','absolute_leakage','coefficient_closure','global_relres','patch_relres','exterior_cfl']},end_Cd_composite=cd,end_Cd_Lamb=cl)

def main(out):
    d=out/'compact';report={'stage':'U11','start':START,'end':END,'reference_job':54527849,'production':False,'native_time_advance':False,'status':'FAIL'}
    try:
        need(tuple(map(int,(out/'window.txt').read_text().split()))==(START,END),'wrong U11 window')
        field=json.loads((d/'field_export_report.json').read_text());need(field['status']=='PASS' and [v['step'] for v in field['snapshots']]==FIELDS,'field audit')
        with (ROOT/'tools/u10r_accepted_history.csv').open() as f:old=list(csv.DictReader(f))
        need([int(v['step']) for v in old]==list(range(1001,4001)),'U10R reference trajectory incomplete')
        lines=(d/'trajectory.log').read_text().splitlines()
        report.update(check_restart_records(lines,old[-1]))
        report['trial_gate_maxima']=validate_trial_records(lines,START,END)
        disk=json.loads((out/'strict_checkpoint_readback.json').read_text())
        need(disk['groups']['continuation']['status']=='PASS' and disk['groups']['restart']['status']=='PASS','strict checkpoint disk readback')
        need([v['step'] for v in disk['groups']['continuation']['states']]==report['checkpoint_steps'],'strict checkpoint disk coverage')
        report['strict_checkpoint_readback_max']=max(v['gate_max'] for v in disk['groups']['continuation']['states'])
        r=load_run(d,START,END);report.update({k:v for k,v in r.items() if k not in ('metrics','steps','cfl')});report.update(profile(d,START,END,r,'project'));report.update(profile6(d,START,END,'history'));report.update(profile7(d,START,END,r,'xxt'));report.update(profile8(d,START,END,'compact'))
        with (d/'performance_history.csv').open() as f:rows=list(csv.DictReader(f))
        need([int(v['step']) for v in rows]==list(range(START+1,END+1)),'missing accepted timestep')
        report['continuation']=summarize(rows,START+1,END)
        report['windows']=[summarize(rows,k+1,k+1000) for k in range(START,END,1000)]
        report['accepted_history_1001_40000']=summarize(old+rows,1001,END)
        # Combined timings are measured across two jobs; never label as uninterrupted walltime.
        report['two_job_step_seconds']=report['accepted_history_1001_40000']['sum_step_s']
        report['near_target_0p36']=report['continuation']['mean_step_s']<=.36
        report['U20_target_0p18']=report['continuation']['mean_step_s']<=.18
        # 4 physical milestones and 1 restart snapshot, separately labeled after verification.
        files=sorted(d.glob('set0.f?????'));need(len(files)==5,'five audit+milestone XUP files required')
        report['restart_XUP_difference']=compare_restart(read_nek(ROOT/'tests/u10r_step4000_reference.xup'),read_nek(files[0]))
        early=json.loads((d/'restart_field_gate.json').read_text());need(early['status']=='PASS' and early['difference']==report['restart_XUP_difference'],'startup XUP audit mismatch')
        report['strong_exterior_divergence']=[measure(read_nek(p)) for p in files]
        report['surface_samples']=[surface(d/f's32.surface.step{k}.csv') for k in range(START+100,END+1,100)]
        for v in report['surface_samples']:need(v['normal_rms']<=1e-4 and v['slip_rms']<=1e-4 and v['sampled_max_penetration']<=1e-3 and v['sampled_max_slip']<=1e-3,'sampled physical surface gate')
        # Keep the actual native files, not generated approximations; move the restart diagnostic out of the sequence.
        new=d/'restart_step4000.xup';need(not new.exists(),'restart diagnostic already exists')
        files[0].rename(new);field['snapshots'][0]['file']=new.name
        for i,p in enumerate(files[1:],1):
            target=d/f'set0.f{i:05d}';need(not target.exists(),'field rename collision');p.rename(target);field['snapshots'][i]['file']=target.name
        field['restart_diagnostic']=field['snapshots'].pop(0)
        (d/'field_export_report.json').write_text(json.dumps(field,indent=2,allow_nan=False)+'\n')
        report['status']='PASS';report['scope']='end-time continuation of accepted physical trajectory; no fresh startup, independent BF validation, full composite volume or native PNPN production claim'
    except Exception as e:report['reason']=str(e)
    (out/'u11_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('U11_REPORT',report['status'],report.get('reason',''),flush=True)
    return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
