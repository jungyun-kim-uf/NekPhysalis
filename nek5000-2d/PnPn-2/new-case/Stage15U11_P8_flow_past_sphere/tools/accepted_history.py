#!/usr/bin/env python3
"""Create Stage15U drag and surface diagnostics from accepted log records.
No invented U20 cage/force columns or unaccepted monitor output.
"""
from pathlib import Path
import sys,math
p=Path(sys.argv[1]);out=Path(sys.argv[2]);rows={};accepted=set();timings={}
for line in (p/'trajectory.log').read_text(errors='replace').splitlines():
 q=line.split()
 if not q:continue
 if q[0]=='EXACT_WALL_FORCE_CLOSURE' and len(q)==14:
  k=int(q[1]);v=list(map(float,q[2:]));assert all(math.isfinite(x) for x in v);rows[k]=v
 elif q[0]=='PERF_STEP' and len(q)==3:accepted.add(int(q[1]));timings[int(q[1])]=float(q[2])
if not accepted or not accepted<=rows.keys():raise ValueError('missing accepted monitor data')
with (out/'drag.dat').open('x') as f:
 f.write('# Stage15U composite/Lamb drag; columns NOT U20 historical schema\n# step time_s Cd_composite Cd_pressure Cd_viscous Cd_Lamb Cd_Lamb_pressure Cd_Lamb_viscous coefficient_closure\n')
 for k in sorted(accepted):
  v=rows[k];f.write(f'{k} '+' '.join(f'{x:.16e}' for x in [k*2e-5,v[5]+v[6],v[5],v[6],v[7]+v[8],v[7],v[8],v[9]])+'\n')
with (out/'surface_history.dat').open('x') as f:
 f.write('# step time_s normal_rms_m_s slip_rms_m_s max_penetration_m_s max_slip_m_s absolute_leakage_m3_s coefficient_closure\n')
 for k in sorted(accepted):f.write(f'{k} '+' '.join(f'{x:.16e}' for x in [k*2e-5,*rows[k][:5],rows[k][9]])+'\n')
print('ACCEPTED_DIAGNOSTICS',len(accepted),'mean_step_s',sum(timings.values())/len(timings))
