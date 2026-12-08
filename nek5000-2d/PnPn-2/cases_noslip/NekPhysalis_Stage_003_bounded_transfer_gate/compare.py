#!/usr/bin/env python3
"""Compare Stage003 new candidate against Stage002 matched-time actual samples.
Also summarize live coefficient phase (pre-update, raw, post-update inferred).
Never compare failed or different-time checkpoints as completed candidates.
"""
from pathlib import Path
import json,numpy as np
from postprocess import rms
out=Path('collected');report={'scope':'Stage003 vs Stage002, not BF errors','matched_final':[],'phase':[]}
for p in (6,8):
 c=out/f'P{p:02d}_new'/'probe_metrics';b=Path('reference_stage002')/f'P{p:02d}'
 if not (c/'report.json').is_file():continue
 rr=json.loads((c/'report.json').read_text());br=json.loads((b/'report.json').read_text());f=[x for x in rr['fields'] if x['step']==1000 and abs(x['time']-.02)<1e-10];g=[x for x in br['fields'] if x['step']==1000 and abs(x['time']-.02)<1e-10]
 if len(f)!=1 or len(g)!=1:continue
 f,g=f[0],g[0];a=np.load(b/'samples.npz');v=np.load(c/f['file']/'samples.npz');row={'P':p,'time':f['time'],'metrics':{k:{'stage002':g[k],'stage003':f[k]} for k in ('Un_RMS','Ut_RMS','Un_sample_max','Ut_sample_max','surface_div_RMS_a_Uinf','near_shell_div_RMS_a_Uinf','absolute_flux_normalized','net_flux_normalized','native_interior_max_Uinf','raw_surface_Cd_pressure','raw_surface_Cd_viscous','raw_surface_Cd_total')}}
 for reg in ('shell','ext'):
  assert np.array_equal(a[reg+'_xy'],v[reg+'_xy']) and np.array_equal(a[reg+'_w'],v[reg+'_w']),'sample coordinates/weights changed'
  w=a[reg+'_w'];x=a[reg];y=v[reg];dp=y[:,2]-x[:,2];dp-=np.average(dp,weights=w);xp=x[:,2]-np.average(x[:,2],weights=w)
  row[reg]={'velocity_relative_difference':rms(y[:,:2]-x[:,:2],w)/max(rms(x[:,:2],w),1e-30),'pressure_gf_relative_difference':rms(dp,w)/max(rms(xp,w),1e-30)}
 report['matched_final'].append(row)
for c in sorted(out.glob('P*')):
 f=c/'stage003_coeff_phase.dat'
 if not f.is_file():continue
 try:
  a=np.loadtxt(f,ndmin=2);assert a.shape[1]==11 and np.isfinite(a).all();before=a[:,4:6];raw=a[:,6:8];beta=a[:,10,None];after=before+beta*(raw-before);delta=after-before
  report['phase'].append(dict(case=c.name,nrows=len(a),first_step=int(a[0,0]),last_logged_step=int(a[-1,0]),max_abs_raw=float(np.max(abs(raw))),max_abs_committed_inferred=float(np.max(abs(after))),max_abs_update=float(np.max(abs(delta))),first_step_rows=a[a[:,0]==1].tolist(),columns='step n time dt Pbefore Phibefore Praw Phiraw pressure_scalar_product velocity_scalar_product beta'))
 except Exception as e:report['phase'].append(dict(case=c.name,error=str(e)))
(out/'comparison.json').write_text(json.dumps(report,indent=2))
print('Matched Stage002 comparisons',len(report['matched_final']),'phase logs',len(report['phase']))
