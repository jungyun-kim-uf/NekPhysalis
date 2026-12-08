#!/usr/bin/env python3
"""Same-P reference comparisons only; no BF or p-convergence claim."""
import json
from pathlib import Path
root=Path('collected');prev=Path('previous_evidence');out=[]
metrics=['Un_RMS','Ut_RMS','Un_sample_max','Ut_sample_max','absolute_flux_normalized','surface_div_RMS_a_Uinf','near_shell_div_RMS_a_Uinf','raw_surface_Cd_total']
def final(path):
    r=json.loads(path.read_text());a=[x for x in r['fields'] if x['step']==r['meta']['numSteps']];assert len(a)==1;return r['meta'],a[0]
for c,ref in [('P05_rigid_native',prev/'P05_rigid_stage003.json'),('P08_new_native',prev/'P08_new_stage004.json'),('P12_extension_native',root/'P12_extension_legacy/probe_metrics/report.json')]:
    try:
        m,v=final(root/c/'probe_metrics/report.json');mr,vr=final(ref);assert m['P']==mr['P'] and abs(v['time']-vr['time'])<1e-9 and abs(m['dt']-mr['dt'])<1e-13
        out.append(dict(case=c,reference=str(ref),P=m['P'],time=v['time'],metrics={k:{'old':vr[k],'new':v[k],'relative_change':(v[k]-vr[k])/max(abs(vr[k]),1e-30)} for k in metrics}))
    except Exception as e:out.append(dict(case=c,reference=str(ref),blocked=str(e)))
(root/'comparison005.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
