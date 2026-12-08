"""Replay real U5 project diagnostics with synthetic U6 metadata only. Not CFD."""
from pathlib import Path
import sys,types,tempfile,subprocess
root=Path(__file__).resolve().parents[1]
shim=types.ModuleType('select_candidate')
for x in ['load_run','compare_metrics','compare_payload','PHYS','ABS']:setattr(shim,x,None)
sys.modules['select_candidate']=shim
sys.path.insert(0,str(root/'tools'))
from analyze_u6 import profile6
from analyze_u5 import profile
raw=Path(sys.argv[1]).read_text();steps={}
for line in raw.splitlines():
 q=line.split()
 if q and q[0]=='STEP':steps[int(q[1])]=[int(q[3])]
assert set(steps)==set(range(1001,1033))
with tempfile.TemporaryDirectory() as td:
 d=Path(td)
 for mode in ['reference','reuse','history','affine']:
  lines=[]
  for line in raw.splitlines():
   q=line.split();lines.append(line)
   if q and q[0]=='U5_MODE':lines.append(f'U6_MODE {mode}')
   if q and q[0]=='U5_PROFILE':
    k=int(q[1]);a=int(mode in ('history','affine') and k>=1003);actions=0 if mode=='reference' else 2;order=(12 if mode=='affine' else 3) if a else 0
    lines.append(f'U6_PROFILE {k} {a} {a} {order} {actions} 0.001 {0.8 if a else 1.0}')
  text='\n'.join(lines)+'\n';(d/'trajectory.log').write_text(text)
  assert profile(d,1000,1032,{'steps':steps},'project')['u5_projection_accepted']==15
  assert profile6(d,1000,1032,mode)['history_accepts']==(30 if mode in ('history','affine') else 0)
  view=subprocess.check_output([sys.executable,str(root/'tools/nek_progress.py'),str(d/'trajectory.log'),'--end','1032'],text=True)
  assert view.count('Fluid done')==32 and 'MODE: ' in view
  print('U6_SYNTHETIC_TAG_REPLAY_PASS',mode)
  (d/'trajectory.log').write_text(text.replace(f'U6_MODE {mode}','U6_MODE unknown'))
  try:profile6(d,1000,1032,mode)
  except ValueError:pass
  else:raise AssertionError('bad mode accepted')
 print('U6_BAD_TAG_REJECT_PASS')
