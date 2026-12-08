#!/usr/bin/env python3
"""U9: single continuous 3000-step validation, no new optimizer or production promotion."""
import csv,json,statistics,sys,math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from select_candidate import load_run,PHYS,ABS
from analyze_u5 import profile,need
from analyze_u6 import profile6
from analyze_u7 import profile7
from analyze_u8 import profile8
from verify_fields import read_nek
from exterior_divergence import measure
MILESTONES=[1128,2000,3000,4000]

def early_field(a,b):
    need(a['step']==b['step']==1128 and abs(a['time']-b['time'])<1e-10,'historical field header')
    i=np.argsort(a['ids']);j=np.argsort(b['ids']);need(np.array_equal(a['ids'][i],b['ids'][j]),'field IDs')
    out={}
    for k in ['x','u','p']:
        x=a[k][i];y=b[k][j];diff=y-x
        out[k]={'rms':float(np.sqrt(np.mean(diff**2))),'max':float(np.max(np.abs(diff))),'relative_rms':float(np.linalg.norm(diff.ravel())/max(np.linalg.norm(x.ravel()),1e-300))}
    # New explicit exterior XUP overlap check; thresholds inherited in scale from raw regression, not a BF test.
    need(out['x']['max']<=1e-10 and out['u']['rms']<=1e-8 and (out['p']['rms']<=1e-9 or out['p']['relative_rms']<=1e-6),'U9 historical XUP regression')
    return out

def surface(path):
    z=np.genfromtxt(path,delimiter=',',names=True);w=z['area_weight_fraction'];n=z['un_m_s'];t=z['ut_m_s'];a=.005
    need(len(z)==1024 and np.isfinite(np.column_stack([z[k] for k in z.dtype.names])).all() and abs(w.sum()-1)<1e-12 and np.all(w>0),'bad surface quadrature')
    return dict(step=int(z['step'][0]),normal_rms=float(np.sqrt(w@(n*n))),slip_rms=float(np.sqrt(w@(t*t))),sampled_max_penetration=float(np.max(abs(n))),sampled_max_slip=float(np.max(abs(t))),net_leakage_m3_s=float(4*np.pi*a*a*(w@n)),absolute_leakage_m3_s=float(4*np.pi*a*a*(w@abs(n))))

def main(out):
    start,end=map(int,(out/'window.txt').read_text().split());need((start,end)==(1000,4000),'wrong U9 window')
    d=out/'compact';report={'stage':'U9','start':start,'end':end,'production':False,'native_time_advance':False,'reference_job':54522699,'status':'FAIL'}
    try:
        field=json.loads((d/'field_export_report.json').read_text());need(field['status']=='PASS' and [v['step'] for v in field['snapshots']]==MILESTONES,'field audit')
        r=load_run(d,start,end);report.update({k:v for k,v in r.items() if k not in ('metrics','steps','cfl')});report.update(profile(d,start,end,r,'project'));report.update(profile6(d,start,end,'history'));report.update(profile7(d,start,end,r,'xxt'));report.update(profile8(d,start,end,'compact'))
        with (ROOT/'tools/u8_compact_reference.csv').open() as f:old={int(v['step']):v for v in csv.DictReader(f)}
        need(set(old)==set(range(1001,1129)),'historical overlap')
        e=[max(abs(r['metrics'][k][j]-float(old[k][key])) for k in old) for j,key in enumerate(PHYS)];report['historical_max_abs_difference']=dict(zip(PHYS,e));need(all(x<=tol for x,tol in zip(e,ABS)),'U8 historical metric regression')
        c=max(abs(r['cfl'][k][1]-float(old[k]['exterior_cfl'])) for k in old);report['historical_CFL_difference']=c;need(c<=1e-6,'U8 historical CFL regression')
        with (d/'performance_history.csv').open() as f:rows=list(csv.DictReader(f))
        report['full_sum_step_s']=sum(float(v['step_s']) for v in rows);report['full_mean_step_s']=report['full_sum_step_s']/len(rows)
        report['windows']=[]
        for lo,hi in [(1001,1128),(1129,2000),(2001,3000),(3001,4000)]:
            q=[v for v in rows if lo<=int(v['step'])<=hi];need(len(q)==hi-lo+1,'window missing');report['windows'].append(dict(start=lo,end=hi,mean_step_s=statistics.mean(float(v['step_s']) for v in q),median_step_s=statistics.median(float(v['step_s']) for v in q),mean_iterations=statistics.mean(int(v['iterations']) for v in q),maxima={k:max(float(v[k]) for v in q) for k in ['normal_rms','slip_rms','max_penetration','max_slip','absolute_leakage','coefficient_closure','global_relres','patch_relres','exterior_cfl']}))
        report['full_sum_field_io_s']=0.
        io={};complete=set()
        for ln in (d/'trajectory.log').read_text().splitlines():
            q=ln.split()
            if q and q[0]=='PERF_FIELD_IO':
                k=int(q[1]);v=float(q[2]);need(k not in io and math.isfinite(v) and v>=0,'bad field timing');io[k]=v
            if q and q[0]=='CHECKPOINT_WRITES_COMPLETED':complete.add(int(q[1]))
        need(set(io)==set(MILESTONES),'missing field I/O profile');need({1998,1999,2000,2998,2999,3000,3998,3999,4000}<=complete,'missing checkpoint writes');report['full_sum_field_io_s']=sum(io.values())
        fields=sorted(d.glob('set0.f?????'));need(len(fields)==4,'four snapshots required')
        report['historical_XUP_difference']=early_field(read_nek(ROOT/'tests/u8_step1128_reference.xup'),read_nek(fields[0]))
        report['strong_exterior_divergence']=[measure(read_nek(p)) for p in fields]
        report['surface_samples']=[surface(d/f's32.surface.step{k}.csv') for k in [*range(1100,4001,100)]]
        report['conditional_40000_hours']=40000*report['full_mean_step_s']/3600
        report['near_target_0p36']=report['full_mean_step_s']<=.36
        report['status']='PASS';report['scope']='longer trajectory/overlap/physical gates only; not independent BF or full-run validation'
    except Exception as e:
        report['reason']=str(e)
    (out/'u9_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False));return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main(Path(sys.argv[1])))
