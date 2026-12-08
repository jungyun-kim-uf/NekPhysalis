#!/usr/bin/env python3
"""Test new parser contracts using U4 log replay + explicit synthetic U5 records.
Does not stand in for actual CFD. No checkpoint/physics regression is mocked as PASS.
Pass a U4 combined trajectory.log from Job 54517461.
"""
from pathlib import Path
import sys,types,tempfile,subprocess
root=Path(__file__).resolve().parents[1]
# Only profile() is exercised; external FAST loader is not called in this test.
shim=types.ModuleType('select_candidate')
for x in ['load_run','compare_metrics','compare_payload','PHYS','ABS']:setattr(shim,x,None)
sys.modules['select_candidate']=shim
sys.path.insert(0,str(root/'tools'))
from analyze_u5 import profile
raw=Path(sys.argv[1]).read_text();steps={}
for line in raw.splitlines():
 q=line.split()
 if q and q[0]=='STEP':steps[int(q[1])]=[int(q[3])]
assert set(steps)==set(range(1001,1033))
with tempfile.TemporaryDirectory() as td:
 d=Path(td)
 for mode,restart,reuse,upper in [('reference',20,False,False),('long',40,False,False),('project',40,True,False),('cheap_upper',20,False,True),('hybrid',40,True,True)]:
  lines=[]
  for line in raw.splitlines():
   q=line.split()
   if not q:continue
   if q[0]=='U4_MODE':lines.append(line);lines.append(f'U5_MODE {mode} {restart} {"T" if reuse else "F"} {"T" if upper else "F"} 1');continue
   if q[0]=='U4_PROFILE':
    k=int(q[1]);it=steps[k][0]
    if upper:q[-4]=str(4*it);q[-1]=str(it)
    lines.append(' '.join(q));attempt=int(reuse and k>1001);lines.append(f'U5_PROFILE {k} {attempt} {attempt} {20*attempt} 2 0.001 {0.8 if attempt else 1.0}');continue
   if q[0]=='U2_INVERSES' and upper:
    k=int(q[1]);it=steps[k][0];lines.append(f'U2_INVERSES {k} 0 {2*it} {it} {5*it}');continue
   lines.append(line)
  text='\n'.join(lines)+'\n';(d/'trajectory.log').write_text(text)
  a=profile(d,1000,1032,{'steps':steps},mode);assert a['u5_projection_attempts']==(31 if reuse else 0)
  view=subprocess.check_output([sys.executable,str(root/'tools/nek_progress.py'),str(d/'trajectory.log')],text=True)
  assert view.count('Fluid done')==32 and 'MODE: ' in view
  print('SYNTHETIC_PROFILE_LOG_CONTRACT_PASS',mode)
  (d/'trajectory.log').write_text(text.replace(f'U5_MODE {mode} {restart}',f'U5_MODE {mode} 99'))
  try:profile(d,1000,1032,{'steps':steps},mode)
  except ValueError:pass
  else:raise AssertionError('bad mode accepted')
 print('BAD_MODE_REJECT_PASS')
