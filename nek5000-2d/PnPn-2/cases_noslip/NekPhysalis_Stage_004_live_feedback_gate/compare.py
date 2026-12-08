#!/usr/bin/env python3
"""Read-only matching of accepted complete Stage004 trajectories to references.
These are differences, not independent BF errors; never use failed cases.
"""
from pathlib import Path
import json,numpy as np
from postprocess import rms
out=Path('collected');summary=json.loads((out/'summary.json').read_text());valid={s['case']:s['valid_complete_trajectory'] for s in summary['status']};report={'scope':'matched-time raw field differences; not BF errors','comparisons':[],'skipped':[]}
keys=('Un_RMS','Ut_RMS','Un_sample_max','Ut_sample_max','surface_div_RMS_a_Uinf','near_shell_div_RMS_a_Uinf','absolute_flux_normalized','net_flux_normalized','native_interior_max_Uinf','raw_surface_Cd_pressure','raw_surface_Cd_viscous','raw_surface_Cd_total')
def select(c,meta=None):
 r=json.loads((c/'report.json').read_text());s=r['meta'] if meta is None else meta
 rows=[f for f in r['fields'] if f['step']==s['numSteps'] and abs(f['time']-s['dt']*s['numSteps'])<1e-10];assert len(rows)==1 and r['final_step_present'] and not r['errors'];return rows[0]
def cmp(name,ref,source):
 if not valid.get(name):raise ValueError('candidate failed completion/live feedback gate')
 c=out/name/'probe_metrics';f=select(c);g=select(ref);assert abs(f['time']-g['time'])<1e-10,'time mismatch';ap=ref/'samples.npz' if source!='stage004' else ref/g['file']/'samples.npz';a=np.load(ap);v=np.load(c/f['file']/'samples.npz');row=dict(case=name,reference=source,time=f['time'],metrics={k:{'reference':g[k],'candidate':f[k]} for k in keys})
 for reg in ('shell','ext'):
  assert np.array_equal(a[reg+'_xy'],v[reg+'_xy']) and np.array_equal(a[reg+'_w'],v[reg+'_w']),'common coordinates/weights changed'
  w=a[reg+'_w'];x=a[reg];y=v[reg];dp=y[:,2]-x[:,2];dp-=np.average(dp,weights=w);xp=x[:,2]-np.average(x[:,2],weights=w)
  row[reg]={'velocity_relative_difference':rms(y[:,:2]-x[:,:2],w)/max(rms(x[:,:2],w),1e-30),'pressure_gf_relative_difference':rms(dp,w)/max(rms(xp,w),1e-30)}
 return row
for name,ref in [('P05_new','P05_rigid_stage003'),('P08_new','P08_new_stage003'),('P12_extension','P12_extension_stage002')]:
 try:report['comparisons'].append(cmp(name,Path('reference')/ref,ref))
 except Exception as e:report['skipped'].append({'case':name,'reason':str(e)})
try:
 assert valid.get('P16_rigid'),'P16 rigid failed gate';report['comparisons'].append(cmp('P16_extension',out/'P16_rigid'/'probe_metrics','stage004'))
except Exception as e:report['skipped'].append({'case':'P16_extension','reason':str(e)})
(out/'comparison.json').write_text(json.dumps(report,indent=2));print(json.dumps({'comparisons':len(report['comparisons']),'skipped':report['skipped']},indent=2))
