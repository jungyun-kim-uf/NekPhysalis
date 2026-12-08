"""Replay actual U6 history records with synthetic U7 metadata. Not a CFD test."""
from pathlib import Path
import sys,types,tempfile,subprocess
root=Path(__file__).resolve().parents[1];shim=types.ModuleType('select_candidate')
for k in ('load_run','compare_metrics','compare_payload','PHYS','ABS'):setattr(shim,k,None)
sys.modules['select_candidate']=shim;sys.path.insert(0,str(root/'tools'))
from analyze_u7 import profile7
from analyze_u6 import profile6
from analyze_u5 import profile
raw=Path(sys.argv[1]).read_text();steps={}
for line in raw.splitlines():
 q=line.split()
 if q and q[0]=='STEP':steps[int(q[1])]=[int(q[3])]
assert set(steps)==set(range(1001,1129))
with tempfile.TemporaryDirectory() as td:
 d=Path(td)
 for mode in ['reference','xxt','patchcache','combined']:
  xxt=mode in ('xxt','combined');patch=mode in ('patchcache','combined');lines=[]
  for line in raw.splitlines():
   q=line.split();lines.append(line)
   if q and q[0]=='U6_MODE':
    lines.append(f'U7_MODE {mode} {"T" if xxt else "F"} {"T" if patch else "F"}')
    if xxt:
     lines.extend(['U7_COARSE_TOPOLOGY 25829 9 0 0','U7_XXT_SETUP_SECONDS 1.0'])
     for j in (1,2,3):lines.extend([f'U7_COARSE_ASSEMBLY {j} 1e-12 1',f'U7_XXT_AUDIT {j} 1e-12 2e-12',f'U7_PRESSURE_PRE_AUDIT {j} 1e-12 2e-12'])
    if patch:
     lines.append('U7_PATCH_SETUP_SECONDS 1.0');lines.extend(f'U7_PATCH_AUDIT {j} 1e-9 0.01' for j in (1,2,3))
   if q and q[0]=='U6_PROFILE':
    k=int(q[1]);it=steps[k][0];lines.append(f'U7_PROFILE {k} {it*int(xxt)} {it*int(patch)} {0.01 if xxt else 0}')
  text='\n'.join(lines)+'\n';(d/'trajectory.log').write_text(text)
  assert profile(d,1000,1128,{'steps':steps},'project')['coarse_dimension']==25829
  assert profile6(d,1000,1128,'history')['history_accepts']==125
  profile7(d,1000,1128,{'steps':steps},mode)
  view=subprocess.check_output([sys.executable,str(root/'tools/nek_progress.py'),str(d/'trajectory.log')],text=True)
  assert view.count('Fluid done')==128 and ('MODE: '+('U6 history reference' if mode=='reference' else mode)) in view
  print('U7_SYNTHETIC_PROFILE_REPLAY_PASS',mode)
  (d/'trajectory.log').write_text(text.replace('U7_PROFILE 1001','U7_PROFILE 1000'))
  try:profile7(d,1000,1128,{'steps':steps},mode)
  except (ValueError,KeyError):pass
  else:raise AssertionError('bad mode counter accepted')
 print('U7_BAD_PROFILE_REJECT_PASS')
