"""Read back real U10R XUP/history, test U11 diagnostic contracts. No raw MPI checkpoint locally."""
from pathlib import Path
import sys, types, json, csv, math, tempfile, shutil
import numpy as np
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'tools'))
# The original FAST helper is not bundled; it is hash checked and copied at HPC setup.
mod=types.ModuleType('select_candidate');mod.PHYS=['normal_rms','slip_rms','max_penetration','max_slip','absolute_leakage','cd_pressure','cd_viscous','cd_lamb_pressure','cd_lamb_viscous','coefficient_closure','pressure_map_rms','traction_map_rms'];mod.ABS=[1e-8,1e-8,1e-7,1e-7,1e-11,1e-7,1e-7,1e-7,1e-7,1e-8,1e-7,1e-7]
for n in ['load_run','compare_metrics','compare_payload']:setattr(mod,n,None)
sys.modules['select_candidate']=mod
from trial_audit_u11 import validate_trial_records
from analyze_u11 import check_restart_records,summarize,FIELDS,START,END
from check_restart_field import compare_restart
from verify_fields import read_nek
from exterior_divergence import measure
from prepare_solver import config
from resolve_inputs import missing,scan,REQUIRED
assert config()[1:]==(4000,40000);print('U11_CONFIG_PASS')
h=read_nek(root/'tests/u10r_step4000_reference.xup');assert compare_restart(h,h)['p']['max']==0
bad=dict(h);bad['u']=h['u']+1e-4
try:compare_restart(h,bad)
except ValueError:print('RESTART_XUP_CORRUPTION_REJECT_PASS')
else:raise AssertionError('corrupt field accepted')
v=measure(h);print('ACTUAL_U10R_STEP4000_DIVERGENCE',v['all_exterior']['rms_per_s'],v['near_exterior_cell_centers_within_5a']['rms_per_s'])
with (root/'tools/u10r_accepted_history.csv').open() as f:rows=list(csv.DictReader(f))
q=summarize(rows,1001,4000);assert abs(q['mean_step_s']-.4110935112326663)<1e-12;print('ACTUAL_U10R_HISTORY_READBACK_PASS',q['mean_step_s'],q['end_Cd_composite'])
lines=['EXACT_WALL_FORCE_CLOSURE 4000 '+' '.join(rows[-1][k] for k in mod.PHYS),'CHECKPOINT_BDF_REPLAY 4000 1e-15 1e-13']+[f'PERF_FIELD_IO {k} 0.05' for k in FIELDS]+[f'CHECKPOINT_WRITES_COMPLETED {k+j}' for k in range(START+1000,END+1,1000) for j in (-2,-1,0)]
a=check_restart_records(lines,rows[-1]);assert len(a['checkpoint_steps'])==108 and max(a['restart_monitor_max_abs_difference'].values())==0;print('36_MILESTONE_TRIPLE_CONTRACT_PASS')
for bad in [lines[:-1],lines+lines[-1:]]:
 try:check_restart_records(bad,rows[-1])
 except ValueError:pass
 else:raise AssertionError('malformed checkpoint records accepted')
trial=['U10R_METADATA 0 0 0 0 0']+[f'U10R_TRIAL_AUDIT {k} 1e-19 2e-19 0 0 0' for k in range(START-2,END+1)]
assert validate_trial_records(trial,START,END)['pressure_shared']==2e-19
for bad in [trial[:-1],trial+trial[-1:],trial[:-1]+[f'U10R_TRIAL_AUDIT {END} 0 2e-12 0 0 0']]:
 try:validate_trial_records(bad,START,END)
 except ValueError:pass
 else:raise AssertionError('bad trial record accepted')
print('36003_TRIAL_RECORD_CONTRACT_AND_REJECTION_PASS')
with tempfile.TemporaryDirectory() as td:
 p=Path(td)/'moved'/'Stage15U10R_P8_flow_past_sphere'/'benchmark_54527849'/'compact';p.mkdir(parents=True)
 for n in REQUIRED['CHECKPOINT_DIR']:(p/n).write_bytes(b'x')
 (p/'RUN_OK').touch();shutil.copy2(root/'tests/u10r_actual_report.json',p.parent/'u10r_report.json')
 assert p in scan([Path(td)])['CHECKPOINT_DIR'];assert len(missing('CHECKPOINT_DIR',p))==96;print('ALL_96_WRONG_CHECKPOINT_HASHES_REJECT_PASS')
 (p/REQUIRED['CHECKPOINT_DIR'][0]).unlink();assert missing('CHECKPOINT_DIR',p);print('MISSING_CHECKPOINT_REJECT_PASS')
# Validate actual recorded recovery SHA list against source diagnostic.
diag=json.loads((root/'tests/u10r_checkpoint_diagnostics.json').read_text());hashes={k:v for s in diag['groups']['recovery']['states'] if s['step'] in (3998,3999,4000) for k,v in s['sha256'].items()}
assert len(hashes)==96 and {n:h for h,n in (l.split() for l in (root/'tools/u10r_restart_SHA256SUMS.txt').read_text().splitlines())}==hashes
print('ACTUAL_RECOVERY_SHA_MANIFEST_96_PASS')
