#!/usr/bin/env python3
"""Matched same-P, same physical time; not BF or promotion gate."""
import json
from pathlib import Path
root=Path('collected');prev=Path('previous_evidence');out=[]
status={x['case']:x for x in json.loads((root/'summary.json').read_text())['status']}; prior={x['case']:x for x in json.loads((prev/'stage005v2_summary.json').read_text())['status']}
metrics=['Un_RMS','Ut_RMS','Un_sample_max','Ut_sample_max','absolute_flux_normalized','surface_div_RMS_a_Uinf','near_shell_div_RMS_a_Uinf','raw_surface_Cd_total','native_interior_max_Uinf']
def final(path):
 r=json.loads(path.read_text());a=[x for x in r['fields'] if x['step']==r['meta']['numSteps']];assert len(a)==1;return r['meta'],a[0]
for name in ('P05_rigid_native','P06_new_native','P08_new_native','P12_extension_native'):
 c=name+'_core';ref=(root/(name+'_control')/'probe_metrics/report.json' if name.startswith('P12') else prev/(name+'_stage005v2.json'))
 try:
  assert status[c].get('valid_complete_trajectory'), 'candidate not valid complete'
  assert (status[name+'_control'] if name.startswith('P12') else prior[name]).get('valid_complete_trajectory'), 'reference not valid complete'
  m,v=final(root/c/'probe_metrics/report.json');mr,vr=final(ref);assert m['P']==mr['P'] and abs(v['time']-vr['time'])<1e-9 and abs(m['dt']-mr['dt'])<1e-13 and m['ranks']==mr['ranks'] and m['map']==mr['map']
  out.append(dict(case=c,reference=str(ref),P=m['P'],time=v['time'],metrics={k:{'old':vr[k],'new':v[k],'relative_change':(v[k]-vr[k])/max(abs(vr[k]),1e-30)} for k in metrics}))
 except Exception as e:out.append(dict(case=c,reference=str(ref),blocked=str(e)))
(root/'comparison006.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
