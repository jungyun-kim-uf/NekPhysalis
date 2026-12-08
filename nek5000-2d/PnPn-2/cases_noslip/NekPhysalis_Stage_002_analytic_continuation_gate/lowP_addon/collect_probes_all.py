#!/usr/bin/env python3
import shutil,json,sys
sys.path.insert(0,str(__import__("pathlib").Path(__file__).resolve().parent.parent))
from pathlib import Path
import numpy as np
from postprocess import rms
root=Path('probes');out=Path('collected_all_002');out.mkdir(exist_ok=False);reports={};rows=[];pairs=[]
for name in ['P03_extension','P05_extension','P06_extension','P08_extension','P10_extension','P12_rigid','P12_extension','P16_rigid','P16_extension']:
    src=root/name;dst=out/name;dst.mkdir(exist_ok=True)
    if not src.is_dir():continue
    for pat in ['CASE_META.json','SIZE','set.par','set.usr','set.box','STAGE12','probe.slurm','executed.sha256','solver_exit_code.txt','postprocess_exit_code.txt','build.log','postprocess.log','slurm_*.log','slurm_*.err','stage*.dat','drag.dat','*selftest.dat','validation_input_audit.dat','zp_run_metadata.txt']:
        for f in src.glob(pat):
            # Dense rank-by-rank sample files need not be duplicated: compact independent samples in probe_metrics.
            if f.name.startswith(('stage37_samples_','stage38_rings_','stage39_samples_')):continue
            if f.is_file():shutil.copy2(f,dst/f.name)
    if (src/'probe_metrics').is_dir():shutil.copytree(src/'probe_metrics',dst/'probe_metrics',dirs_exist_ok=True)
    rep=src/'probe_metrics/report.json'
    if rep.exists():
        r=json.loads(rep.read_text());reports[name]=r
        rows.extend(dict(case=name,**x) for x in r['fields'])
for P in [12,16]:
    rn=f'P{P}_rigid';en=f'P{P}_extension'
    if rn not in reports or en not in reports:continue
    for r in reports[rn]['fields']:
        e=[x for x in reports[en]['fields'] if x['step']==r['step'] and abs(x['time']-r['time'])<1e-10]
        if len(e)!=1:continue
        e=e[0];a=np.load(root/rn/'probe_metrics'/r['file']/'samples.npz');b=np.load(root/en/'probe_metrics'/e['file']/'samples.npz');row=dict(P=P,step=r['step'],time=r['time'],scope='candidate vs rigid paired trajectory; NOT BF error')
        for key in ['shell','ext']:
            if not np.array_equal(a[key+'_xy'],b[key+'_xy']):raise ValueError('sample point mismatch')
            w=a[key+'_w'];u=a[key];v=b[key];dp=v[:,2]-u[:,2];dp-=np.average(dp,weights=w);den=rms(u[:,2]-np.average(u[:,2],weights=w),w)
            row[key+'_velocity_difference_RMS_Uinf']=rms(v[:,:2]-u[:,:2],w);row[key+'_velocity_difference_relative_L2']=rms(v[:,:2]-u[:,:2],w)/max(rms(u[:,:2],w),1e-30);row[key+'_pressure_gf_difference_RMS']=rms(dp,w);row[key+'_pressure_gf_difference_relative_L2']=rms(dp,w)/max(den,1e-30)
        pairs.append(row)
for f in ['INPUT_SHA256SUMS.txt','LOWP_INPUT_SHA256SUMS.txt','LOWP_JOB_ID.txt','core_source.txt']:
    if (root/f).exists():shutil.copy2(root/f,out/f)
if Path('probe_input_verification.log').exists():shutil.copy2('probe_input_verification.log',out/'probe_input_verification.log')
(out/'probe_summary.json').write_text(json.dumps(dict(cases=rows,pairs=pairs,missing=[n for n in ['P03_extension','P05_extension','P06_extension','P08_extension','P10_extension','P12_rigid','P12_extension','P16_rigid','P16_extension'] if n not in reports],scope='short trajectories only; missing/failed jobs not passes'),indent=2))
