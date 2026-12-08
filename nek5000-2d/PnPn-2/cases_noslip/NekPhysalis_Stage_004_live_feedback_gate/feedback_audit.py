#!/usr/bin/env python3
"""Validate actual live feedback from paired pre- and post-commit records.
This gate is numerical/provenance only; it does not prove physical accuracy.
A failed solver may still produce valid partial phase records, never a final PASS.
"""
import argparse,json,math
from pathlib import Path
import numpy as np

def audit(case):
 case=Path(case); meta=json.loads((case/'CASE_META.json').read_text()); beta=float(meta['beta']);dt=float(meta['dt']);end=int(meta['numSteps'])
 a=[];after=[];f=case/'stage004_coeff_phase.dat'
 if not f.is_file():raise ValueError('missing actual phase log')
 lines=[x.split() for x in f.read_text().splitlines() if x.strip() and not x.startswith('#')]
 if len(lines)%2 or not lines:raise ValueError('empty/unpaired phase log')
 for x,y in zip(lines[::2],lines[1::2]):
  if len(x)!=11 or len(y)!=4:raise ValueError('wrong pre/post record width')
  xx=np.array([float(v.replace('D','E')) for v in x]);yy=np.array([float(v.replace('D','E')) for v in y]);
  if not np.isfinite(xx).all() or not np.isfinite(yy).all():raise ValueError('nonfinite coefficient record')
  if xx[0]!=yy[0] or xx[1]!=-yy[1] or xx[1] not in (1,2,3):raise ValueError('mismatched pre/post records')
  a.append(xx);after.append(yy[2:])
 a=np.array(a);after=np.array(after);before=a[:,4:6];raw=a[:,6:8];b=a[:,10,None];expect=(1-b)*before+b*raw
 err=float(np.max(abs(after-expect)/np.maximum(1,abs(expect))));betaerr=float(np.max(abs(b-beta)));dterr=float(np.max(abs(a[:,3]-dt)));timeerr=float(np.max(abs(a[:,2]-dt*a[:,0])));updates=float(np.max(abs(after-before)));nonzero=float(np.max(abs(after)));final=a[:,0]==end;last=int(a[:,0].max());nend=int(final.sum());modes=sorted(set(a[final,1].astype(int)));finalmax=float(np.max(abs(after[final]))) if final.any() else 0.;
 steps=sorted(set(a[:,0].astype(int)));expected_steps=set(range(0,min(end,30)+1))|set(range(25,end+1,25))|{end};missing=sorted(expected_steps-set(steps));invalid_modes=[st for st in steps if sorted(a[a[:,0]==st,1].astype(int).tolist())!=[1,2,3]]
 solver_exit=(case/'solver_exit_code.txt').read_text().strip() if (case/'solver_exit_code.txt').exists() else 'missing';passed=bool(beta>0 and betaerr<=1e-12 and dterr<=1e-12 and timeerr<=1e-9 and err<=1e-11 and updates>1e-12 and nonzero>1e-12 and finalmax>1e-12 and last==end and nend==3 and modes==[1,2,3] and not missing and not invalid_modes and solver_exit=='0')
 return dict(pass_live_feedback=passed,scope='actual pre/post commit, not inferred; not physical validation',expected_beta=beta,max_beta_error=betaerr,max_dt_error=dterr,max_time_error=timeerr,max_update_formula_relative_error=err,max_actual_update=updates,max_actual_committed=nonzero,last_logged_step=last,final_committed_max=finalmax,final_mode_count=nend,missing_logged_steps=missing,invalid_mode_steps=invalid_modes,solver_exit=solver_exit,nrows=len(a))

def main():
 p=argparse.ArgumentParser();p.add_argument('--case',type=Path,required=True);a=p.parse_args();
 try:r=audit(a.case)
 except Exception as e:r={'pass_live_feedback':False,'error':str(e)}
 (a.case/'feedback_audit.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2));return 0 if r['pass_live_feedback'] else 1
if __name__=='__main__':raise SystemExit(main())
