#!/usr/bin/env python3
"""Three paired particular-field branches of verified 9R, same P8 masks."""
import argparse,json,shutil,subprocess
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import Stage9Z as sz
HERE=Path(__file__).resolve().parent
CASES={'V1_FROZEN_PAIR':1,'V2_LIVE_CONVECTION':2,'V3_LIVE_BDF2':3}
def patch(s,start,mode):
    a,b,blk=sp.get_sub(s,'s35ad_axisym8_update')
    old='      s35pbar=0.0\n'
    blk=sz.once(blk,old,
      '      call vv_update(beta_coeff)\n'
      '      call vv_subtract_shell(s35ng,s35gx,s35uz,s35ur,s35pp)\n'+old)
    s=s[:a]+blk+s[b:]
    a,b,blk=sp.get_sub(s,'s35bd_direct_exterior_velocity_cage')
    blk=sz.once(blk,'      call sn_apply_ghost\n',
          '      call sn_apply_ghost\n      call vv_apply_cage\n')
    s=s[:a]+blk+s[b:]
    f=(HERE/'vv_coupling.f').read_text().replace('VVSTART',str(start)).replace('VVMODE',str(mode))
    sp.req(max(len(l) for l in f.splitlines() if not l.startswith('c'))<=72,'fixed form')
    return s+'\n'+f
def prepare(base,out,steps,start,mode_select):
    sp.req(steps in (1000,20000) and 2<start<steps and start%100==0,
           'steps=1000 or 20000; activation multiple of 100')
    sp.req(mode_select in ('all','frozen','live','bdf'),'mode selection')
    src,manifest,bf,com=v.verify_base(base)
    sp.req(sp.sha(src/'ne_coeff_history.dat')=='f7559f53cfedca38812351e137e14604ded2ae57b7a6a03341ab467cebefa501','baseline trajectory hash')
    prov=json.loads((HERE/'validation/transfer.json').read_text())
    sp.req(sp.sha(src/'set0.f00002')==prov['source_field_sha256'],'actual source force field hash')
    for nm in ('vv_tables.dat','vv_tables.npz'):
        sp.req(sp.sha(HERE/nm)==prov[nm+'_sha256'],'runtime table hash: '+nm)
    sp.req(not out.exists(),'output exists; do not overwrite')
    out.mkdir(parents=True)
    shutil.copy2(bf,out/'bf_reference_t0p4.npz')
    shutil.copy2(HERE/'vv_tables.npz',out/'vv_tables.npz')
    (out/'vv_tables.sha256').write_text(sp.sha(out/'vv_tables.npz')+'\n')
    h,raw,comm,last,rec=sp.coefficient_history(src)
    np.savez(out/'V_BASELINE_COEFF.npz',raw=raw[:steps+1],committed=comm[:steps+1])
    (out/'V_BASELINE_COEFF.sha256').write_text(sp.sha(out/'V_BASELINE_COEFF.npz')+'\n')
    cfg={}
    for name,mode in CASES.items():
        if mode_select!='all' and mode!=dict(frozen=1,live=2,bdf=3)[mode_select]:continue
        d=out/name;d.mkdir()
        for _,rel in manifest:
            dest=d/rel;dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dest)
        shutil.copy2(HERE/'vv_tables.dat',d/'vv_tables.dat')
        (d/'vv_precheck.dat').write_text(' '.join(f'{x:.17e}' for x in comm[start-1])+'\n')
        f=d/'set.usr';f.write_text(patch(f.read_text(),start,mode))
        f=d/'set.par';s=f.read_text()
        s=sz.once(s,'numSteps = 40000',f'numSteps = {steps}')
        s=sz.once(s,'writeInterval = 10000',f'writeInterval = {steps//4}')
        f.write_text(s)
        f=d/'set.slurm';s=sz.patch_slurm(f.read_text(),name,steps,32)
        s=sz.once(s,'cd "${SLURM_SUBMIT_DIR:?}"\n','')
        marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
        s=sz.once(s,marker,marker+f'\n[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case directory"')
        marker=f"printf '%s\\n' '{steps} 32' > QH_COMPLETE"
        s=sz.once(s,marker,'test -s vv_history.dat && test -s vv_force.dat || fail "missing V records"\n'+marker)
        f.write_text(s);subprocess.run(['bash','-n',str(f)],check=True)
        cc=json.loads((d/'sf_config.json').read_text())
        cc.update(stage10v=name,mode=mode,activation_step=start,steps=steps,
          write_interval=steps//4,final_time=steps*2e-5,extraction_radius=1.14,
          status='experimental_paired_particular_runtime_unvalidated',
          milestones=[k for k in cc['milestones'] if k<=steps])
        (d/'sf_config.json').write_text(json.dumps(cc,indent=2))
        (d/'QH_READY').write_text('Stage10V paired particular field; no new pressure pins or forcing\n')
        sp.write_manifest(d,[rel for _,rel in manifest]+['vv_tables.dat','vv_precheck.dat'])
        sp.verify(d)
        changed={rel for hh,rel in manifest if sp.sha(d/rel)!=hh}
        sp.req(changed<={'set.usr','set.par','set.slurm','sf_config.json','QH_READY'},
               'unexpected input change')
        cfg[name]=cc
        print(name,'PREP PASS',len(manifest)+2,flush=True)
    (out/'QH_PAIR.json').write_text(json.dumps(cfg,indent=2))
    (out/'QH_PAIR_READY').write_text(sp.sha(out/'QH_PAIR.json')+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--steps',type=int,default=20000)
    p.add_argument('--activation',type=int,default=18000)
    p.add_argument('--select',choices=['all','frozen','live','bdf'],default='all')
    a=p.parse_args()
    prepare(a.baseline.resolve(),a.out.resolve(),a.steps,a.activation,a.select)
