"""Actual U7 XXT log with synthetic U8 tags; parser-only regression, not CFD."""
from pathlib import Path
import sys,types,tempfile,subprocess
root=Path(__file__).resolve().parents[1];shim=types.ModuleType('select_candidate')
for k in ('load_run','compare_metrics','compare_payload','PHYS','ABS'):setattr(shim,k,None)
sys.modules['select_candidate']=shim;sys.path.insert(0,str(root/'tools'))
from analyze_u8 import profile8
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
 for mode in ['reference','trace','reaction','compact']:
  tr=mode in ('trace','compact');rx=mode in ('reaction','compact');lines=[]
  for line in raw.splitlines():
   q=line.split();lines.append(line)
   if q and q[0]=='U7_MODE':
    lines.append(f'U8_MODE {mode} {"T" if tr else "F"} {"T" if rx else "F"}')
    if tr or rx:lines.extend(['U8_PORT_LAYOUT 120 50 80 2',*[f'U8_PORT_AUDIT {j} 1e-13 2e-13 1e-14 1e-14' for j in (1,2,3)]])
   if q and q[0]=='U7_PROFILE':lines.append(f'U8_PROFILE {q[1]} {10*int(tr)} {12*int(rx)} 0.01 0.02')
  text='\n'.join(lines)+'\n';(d/'trajectory.log').write_text(text)
  assert profile(d,1000,1128,{'steps':steps},'project')['coarse_dimension']==25829
  assert profile6(d,1000,1128,'history')['history_accepts']==125
  profile7(d,1000,1128,{'steps':steps},'xxt');profile8(d,1000,1128,mode)
  view=subprocess.check_output([sys.executable,str(root/'tools/nek_progress.py'),str(d/'trajectory.log')],text=True)
  assert view.count('Fluid done')==128 and ('MODE: '+('U7 XXT reference' if mode=='reference' else mode)) in view
  print('U8_SYNTHETIC_PROFILE_REPLAY_PASS',mode)
  (d/'trajectory.log').write_text(text.replace('U8_PROFILE 1001','U8_PROFILE 1000'))
  try:profile8(d,1000,1128,mode)
  except (ValueError,KeyError):pass
  else:raise AssertionError('bad mode counter accepted')
 print('U8_BAD_PROFILE_REJECT_PASS')
